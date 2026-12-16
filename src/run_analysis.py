"""Сборка метрик по предрегистрации (запуск: python -m src.run_analysis из корня репо).

Читает матрицы счётчиков (results/counts/) и глубину библиотек (results/depth/),
нормирует RPM по выравненным ридам, считает первичный и вторичные эндпоинты
из config/preregistration.yaml, пишет results/metrics.json.
"""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import mannwhitneyu

from src.analysis.auc_ci import bootstrap_auc_ci, delong_auc_ci, roc_auc
from src.analysis.confounders import adjusted_effect
from src.analysis.normalize import apply_scale, ercc_scale_factors, log_transform, rpm
from src.analysis.verdict import evaluate_verdict
from src.quant.parse import read_depth_file, read_featurecounts, read_telescope_counts

EARLY_STAGES = {"I", "II", "I-II", "I/II", "IA", "IB", "IIA", "IIB",
                "1", "2", "1-2", "STAGE I", "STAGE II"}


def bh_fdr(pvals):
    """Benjamini-Hochberg: массив p -> массив FDR."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    fdr = np.empty(n)
    fdr[order] = np.clip(ranked, 0, 1)
    return fdr


def locus_mannwhitney_fdr(expr: pd.DataFrame, case: pd.Series, ctrl: pd.Series):
    """FDR (BH) по каждому локусу: Mann-Whitney, случаи против контролей."""
    pvals = np.array([mannwhitneyu(expr.loc[l, case], expr.loc[l, ctrl]).pvalue
                      for l in expr.index])
    return bh_fdr(pvals)


def load_locus_matrix(counts_dir: Path, sample_ids) -> pd.DataFrame:
    per_sample = {s: read_telescope_counts(counts_dir / f"{s}.tsv") for s in sample_ids}
    return pd.DataFrame(per_sample).fillna(0)


def rename_to_samples(df: pd.DataFrame, sample_ids) -> pd.DataFrame:
    """Колонки featureCounts (пути к BAM) -> имена образцов; порядок = sample_ids."""
    ids = set(sample_ids)
    ren = {}
    for c in df.columns:
        stem = Path(str(c)).stem
        ren[c] = stem if stem in ids else c
    return df.rename(columns=ren).reindex(columns=list(sample_ids))


def compute_scores(loci: pd.DataFrame, fam_counts: pd.DataFrame,
                   depth: pd.Series):
    """Нормировка: RPM по глубине библиотеки + масштабирование по ERCC.

    Возвращает (expr, family_score): нормированная матрица локусов HML-2
    и агрегат семейства (первичный признак).
    """
    expr = rpm(loci, depth)
    ercc_rows = fam_counts.index[fam_counts.index.str.startswith("ERCC")]
    if len(ercc_rows) > 0:
        ercc_sum = fam_counts.loc[ercc_rows].fillna(0).sum(axis=0)
        if (ercc_sum > 0).all():
            expr = apply_scale(expr, ercc_scale_factors(ercc_sum, depth))
        else:
            print("внимание: нулевые ERCC-счётчики в части образцов — "
                  "масштабирование по ERCC пропущено")
    return expr, log_transform(expr.sum(axis=0))


def two_group_auc(family_score: pd.Series, mask_a: pd.Series, mask_b: pd.Series):
    """AUC(mask_a против mask_b) по family_score; None если группа пуста."""
    if mask_a.sum() == 0 or mask_b.sum() == 0:
        return None
    m = mask_a | mask_b
    y = mask_a[m].astype(int)
    return float(roc_auc(family_score[m], y))


def _map_symbols(gtf_path: Path, symbols):
    """Символы генов -> id для индекса матрицы счётчиков.

    featureCounts по gencode считает по gene_id (ENSG), а прокси-гены в
    пререгистрации заданы символами; в синтетических данных индекс — символы.
    """
    if not gtf_path.exists():
        return {s.upper(): [s] for s in symbols}
    wanted = {s.upper(): [] for s in symbols}
    pat = re.compile(r'gene_id "([^"]+)";.*?gene_name "([^"]+)"')
    with gtf_path.open(encoding="utf-8") as fh:
        for line in fh:
            m = pat.search(line)
            if m is None:
                continue
            gid, gname = m.group(1), m.group(2).upper()
            if gname in wanted and gid not in wanted[gname]:
                wanted[gname].append(gid)
            if all(wanted[s.upper()] for s in symbols):
                break
    return wanted


def main():
    cfg = yaml.safe_load(Path("config/preregistration.yaml").read_text(encoding="utf-8"))
    samples = pd.read_csv("config/samples.tsv", sep="\t").set_index("sample_id")
    ids = list(samples.index)

    labels = (samples["cohort"] == cfg["cohorts"]["case"]).astype(int)
    case = samples["cohort"] == cfg["cohorts"]["case"]
    ctrl = samples["cohort"] == cfg["cohorts"]["control"]
    other = samples["cohort"].isin(cfg["cohorts"]["other_cancer"])

    # глубина библиотек: уникальные + мультимаппирующиеся риды (run_hisat2.sh, NH-теги)
    depth_stats = pd.DataFrame(
        {s: read_depth_file(f"results/depth/{s}.tsv") for s in ids}).T.astype(float)
    depth = depth_stats["total_mapped"]

    loci = load_locus_matrix(Path("results/counts/telescope"), ids)
    fam_counts = rename_to_samples(
        read_featurecounts("results/counts/family_counts.tsv"), ids)
    gene_counts = rename_to_samples(
        read_featurecounts("results/counts/gene_counts.tsv"), ids)

    # нормировка: RPM по всем выравненным ридам + масштабирование по ERCC
    expr, family_score = compute_scores(loci, fam_counts, depth)

    # конфаундеры: прокси клеточного состава + воспаление + центр сбора;
    # символы генов переводятся в id матрицы счётчиков (_map_symbols)
    all_symbols = [g for genes in cfg["confounders"]["cell_proxies"].values()
                   for g in genes] + list(cfg["confounders"]["inflammation_proxies"])
    sym_map = _map_symbols(Path("data/ref/gencode.v27.annotation.gtf"), all_symbols)

    def proxy_score(symbols):
        ids = [i for s in symbols for i in sym_map.get(s.upper(), [s])]
        rows = gene_counts.reindex(ids).dropna(how="all")
        if len(rows) == 0:
            return None
        return log_transform(rpm(rows.fillna(0), depth).sum(axis=0))

    proxies = {}
    for cell, genes in cfg["confounders"]["cell_proxies"].items():
        score = proxy_score(genes)
        if score is not None:
            proxies[cell] = score
    infl = proxy_score(cfg["confounders"]["inflammation_proxies"])
    if infl is not None:
        proxies["inflammation"] = infl

    batch_col = cfg["confounders"]["batch_column"]
    batch_dummies = pd.get_dummies(samples[batch_col], prefix=batch_col,
                                   drop_first=True).astype(float)
    cov = pd.concat([pd.DataFrame(proxies), batch_dummies], axis=1)

    # первичный эндпоинт: LC vs HD
    primary = case | ctrl
    auc, lo, hi = bootstrap_auc_ci(family_score[primary], labels[primary],
                                   n_boot=cfg["report"]["bootstrap_replicates"],
                                   seed=cfg["seed"])
    _, dlo, dhi = delong_auc_ci(family_score[primary], labels[primary])
    adj = adjusted_effect(family_score[primary], labels[primary], cov.loc[primary])

    # локусный уровень: Mann-Whitney + BH-FDR
    fdr = locus_mannwhitney_fdr(expr, case, ctrl)

    # ранние стадии (I-II) против здоровых
    auc_early = auc_early_ci = None
    n_early = None
    stage = samples["stage"] if "stage" in samples.columns else None
    if stage is not None:
        early = case & stage.astype(str).str.strip().str.upper().isin(EARLY_STAGES)
        n_early = int(early.sum())
        if early.sum() > 0:
            m = early | ctrl
            auc_early, elo, ehi = bootstrap_auc_ci(
                family_score[m], labels[m],
                n_boot=cfg["report"]["bootstrap_replicates"], seed=cfg["seed"] + 1)
            auc_early_ci = [elo, ehi]

    # уровни значимости для счётчиков локусов — только из пререгистрации
    fdr_g = cfg["verdict"]["green"]["significant_loci_fdr_max"]
    fdr_r = cfg["verdict"]["red"]["significant_loci_fdr_max"]

    metrics = {
        "n_case": int(case.sum()), "n_ctrl": int(ctrl.sum()),
        "n_other": int(other.sum()), "n_early": n_early,
        "auc": auc, "auc_ci": [lo, hi], "auc_delong_ci": [dlo, dhi],
        "auc_early_vs_ctrl": auc_early, "auc_early_ci": auc_early_ci,
        "adjusted_coef": adj["coef"], "adjusted_p": adj["p"],
        "adjusted_converged": adj["converged"],
        "covariates_used": adj["covariates"],
        "n_loci_fdr05": int((fdr < fdr_g).sum()), "n_loci_fdr10": int((fdr < fdr_r).sum()),
        "top_loci": sorted(
            [(str(l), float(f)) for l, f in zip(expr.index, fdr) if f < fdr_r],
            key=lambda t: t[1])[:10],
        "auc_case_vs_other": two_group_auc(family_score, case, other),
        "auc_other_vs_ctrl": two_group_auc(family_score, other, ctrl),
        "control_te_auc": {},
        "mapping": {
            "median_multi_fraction": float(
                (depth_stats["multi_mapped"] / depth_stats["total_mapped"]).median()),
            "min_total_mapped": float(depth_stats["total_mapped"].min()),
        },
        "qc_flags": [s for s in ids
                     if depth_stats.loc[s, "total_mapped"] < cfg["qc"]["min_aligned_reads"]],
        "notes": ["гистология LUAD/LUSC в метаданных GSE174302 не гарантирована"],
    }

    for ep in cfg["endpoints"]["secondary"]:
        for fam in ep.get("features", []):
            rows = fam_counts.index[fam_counts.index.str.contains(fam, regex=False)]
            if len(rows) > 0:
                score = log_transform(rpm(fam_counts.loc[rows].fillna(0), depth).sum(axis=0))
                metrics["control_te_auc"][fam] = two_group_auc(score, case, ctrl)

    metrics["verdict"] = evaluate_verdict(
        {"auc": metrics["auc"], "auc_ci_low": metrics["auc_ci"][0],
         "adjusted_p": metrics["adjusted_p"], "n_loci_fdr05": metrics["n_loci_fdr05"],
         "n_loci_fdr10": metrics["n_loci_fdr10"],
         "auc_case_vs_other": metrics["auc_case_vs_other"]},
        cfg["verdict"])

    Path("results/metrics.json").write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"metrics.json готов: AUC={auc:.3f} ({lo:.3f}-{hi:.3f}), "
          f"вердикт={metrics['verdict']['verdict']}")


if __name__ == "__main__":
    main()
