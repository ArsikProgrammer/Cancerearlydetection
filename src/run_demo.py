"""Демо-прогон MVP на синтетических данных: анализ → отчёт → HTML-дашборд.

Запуск: python -m src.run_demo
Результаты: results/demo/{metrics.json, report.md} и docs/demo.html

Когорты симуляции повторяют размеры GSE174302 (35 LC, 46 HD, 149 других раков)
с заранее заданным эффектом. Это демонстрация пайплайна, а не
биомедицинский результат.
"""
import datetime
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from src.quant.parse import read_depth_file, read_featurecounts
from src.run_analysis import (EARLY_STAGES, compute_scores, load_locus_matrix,
                              locus_mannwhitney_fdr, main as analysis_main,
                              rename_to_samples)
from src.run_report import main as report_main
from src.sim import simulate_counts

REPO = Path(__file__).resolve().parents[1]

ACCENT = "#0f6e63"
INK = "#1c1c1a"
MUTED = "#6f6f68"
FAINT = "#b8b7b0"
GRID = "#e4e3dd"

VERDICT_RU = {"green": "ЗЕЛЁНЫЙ", "yellow": "ЖЁЛТЫЙ", "red": "КРАСНЫЙ"}
VERDICT_COLOR = {"green": "#1e7a3c", "yellow": "#9a6200", "red": "#b3261e"}
VERDICT_TINT = {"green": "#e9f2ea", "yellow": "#f6efdf", "red": "#f6e6e3"}
MODIFIER_RU = {"lung_enriched": "лёгкое-обогащённый",
               "pan_cancer": "пан-раковый",
               "lung_specific_or_unclear": "не определён"}


# ----------------------------------------------------------------- расчёт ---

def roc_curve_points(scores, labels):
    """Точки ROC-кривой (FPR, TPR) включая начало (0, 0)."""
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    order = np.argsort(-scores, kind="mergesort")
    y = labels[order]
    tpr = np.concatenate([[0.0], np.cumsum(y) / max(y.sum(), 1)])
    fpr = np.concatenate([[0.0], np.cumsum(1 - y) / max((1 - y).sum(), 1)])
    return fpr.tolist(), tpr.tolist()


def locus_fdr(expr: pd.DataFrame, case: pd.Series, ctrl: pd.Series):
    """Локусы с FDR по возрастанию — данные для графика."""
    fdr = locus_mannwhitney_fdr(expr, case, ctrl)
    return [{"name": str(l), "fdr": float(f)}
            for l, f in sorted(zip(expr.index, fdr), key=lambda t: t[1])]


def build_demo_inputs(demo_dir: Path):
    """Симуляция когорт GSE174302 + запись входов конвейера."""
    sim = simulate_counts(n_case=35, n_ctrl=46, n_other=149, n_loci=20,
                          effect_loci=8, effect=1.2, other_effect=0.3,
                          seed=20261107)
    ids = list(sim["hml2_loci"].columns)
    for sub in ("config", "results/counts/telescope", "results/depth"):
        (demo_dir / sub).mkdir(parents=True, exist_ok=True)
    shutil.copy(REPO / "config" / "preregistration.yaml",
                demo_dir / "config" / "preregistration.yaml")

    # 86% ранних стадий среди случаев — как в GSE174302
    stages = ["I-II"] * 30 + ["III-IV"] * 5 + [""] * 195
    pd.DataFrame({
        "sample_id": ids, "srr": ids,
        "cohort": ["lung_cancer"] * 35 + ["healthy"] * 46 + ["colorectal"] * 149,
        "center": sim["centers"].values, "stage": stages,
    }).to_csv(demo_dir / "config" / "samples.tsv", sep="\t", index=False)

    for s in ids:
        rows = ["# telescope report", "transcript\tfinal_count"]
        rows += [f"{loc}\t{int(c)}" for loc, c in sim["hml2_loci"][s].items()]
        (demo_dir / "results" / "counts" / "telescope" / f"{s}.tsv").write_text(
            "\n".join(rows) + "\n")

    fam = pd.concat([sim["control_te"],
                     pd.DataFrame([sim["ercc"]], index=["ERCC-00002"])])
    infl = pd.DataFrame(
        np.random.default_rng(11).poisson(40.0, size=(2, len(ids))),
        index=["IL6", "S100A8"], columns=ids)
    gene = pd.concat([sim["genes"], infl])
    for name, mat in [("family_counts", fam), ("gene_counts", gene)]:
        df = mat.reset_index().rename(columns={"index": "Geneid"})
        for col in ("Chr", "Start", "End", "Strand", "Length"):
            df[col] = 0
        df.to_csv(demo_dir / "results" / "counts" / f"{name}.tsv",
                  sep="\t", index=False)

    for s in ids:
        total = int(sim["aligned_reads"][s])
        multi = total // 5
        (demo_dir / "results" / "depth" / f"{s}.tsv").write_text(
            f"metric\tvalue\nuniquely_mapped\t{total - multi}\n"
            f"multi_mapped\t{multi}\ntotal_mapped\t{total}\n")
    return sim


def compute_demo_data(demo_dir: Path) -> dict:
    """Метрики (из run_analysis) + данные для графиков."""
    samples = pd.read_csv(demo_dir / "config" / "samples.tsv",
                          sep="\t").set_index("sample_id")
    ids = list(samples.index)
    case = samples["cohort"] == "lung_cancer"
    ctrl = samples["cohort"] == "healthy"
    early = case & samples["stage"].astype(str).str.upper().isin(EARLY_STAGES)

    depth_stats = pd.DataFrame(
        {s: read_depth_file(demo_dir / f"results/depth/{s}.tsv") for s in ids}
    ).T.astype(float)
    loci = load_locus_matrix(demo_dir / "results" / "counts" / "telescope", ids)
    fam_counts = rename_to_samples(read_featurecounts(
        demo_dir / "results" / "counts" / "family_counts.tsv"), ids)
    expr, family_score = compute_scores(loci, fam_counts,
                                        depth_stats["total_mapped"])

    labels = case.astype(int)
    fpr_p, tpr_p = roc_curve_points(family_score[case | ctrl], labels[case | ctrl])
    fpr_e, tpr_e = roc_curve_points(family_score[early | ctrl], labels[early | ctrl])

    metrics = json.loads(
        (demo_dir / "results" / "metrics.json").read_text(encoding="utf-8"))
    cfg = yaml.safe_load(
        (demo_dir / "config" / "preregistration.yaml").read_text(encoding="utf-8"))
    return {
        "metrics": metrics,
        "thresholds": cfg["verdict"],
        "roc_primary": {"fpr": fpr_p, "tpr": tpr_p},
        "roc_early": {"fpr": fpr_e, "tpr": tpr_e},
        "loci": locus_fdr(expr, case, ctrl),
    }


# ---------------------------------------------------------------- графики ---

def svg_roc(curve_p, curve_e, auc_p, auc_e, size=360):
    ml, mr, mt, mb = 42, 10, 10, 34
    w = size - ml - mr
    h = size - mt - mb

    def pt(fpr, tpr):
        return f"{ml + fpr * w:.1f},{mt + (1 - tpr) * h:.1f}"

    def polyline(c):
        return " ".join(pt(x, y) for x, y in zip(c["fpr"], c["tpr"]))

    parts = [f'<svg class="chart" viewBox="0 0 {size} {size}" role="img" '
             f'aria-label="ROC-кривые: случаи против здоровых">']
    for g in np.linspace(0, 1, 5):
        x = ml + g * w
        y = mt + (1 - g) * h
        parts.append(f'<line x1="{x:.1f}" y1="{mt}" x2="{x:.1f}" y2="{mt + h}" '
                     f'stroke="{GRID}" stroke-width="1"/>')
        parts.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{ml + w}" y2="{y:.1f}" '
                     f'stroke="{GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{x:.1f}" y="{mt + h + 16}" class="ax" '
                     f'text-anchor="middle">{g:g}</text>')
        parts.append(f'<text x="{ml - 8}" y="{y + 4:.1f}" class="ax" '
                     f'text-anchor="end">{g:g}</text>')
    parts.append(f'<line x1="{ml}" y1="{mt}" x2="{ml + w}" y2="{mt + h}" '
                 f'stroke="{FAINT}" stroke-width="1" stroke-dasharray="4 4"/>')
    parts.append(f'<polyline points="{polyline(curve_e)}" fill="none" '
                 f'stroke="{MUTED}" stroke-width="2" stroke-dasharray="6 4"/>')
    parts.append(f'<polyline points="{polyline(curve_p)}" fill="none" '
                 f'stroke="{ACCENT}" stroke-width="2.5"/>')
    parts.append(f'<text x="{ml + w / 2:.0f}" y="{size - 4}" class="ax" '
                 f'text-anchor="middle">доля ложных срабатываний</text>')
    parts.append(f'<text x="12" y="{mt + h / 2:.0f}" class="ax" '
                 f'text-anchor="middle" transform="rotate(-90 12 {mt + h / 2:.0f})">'
                 f'доля истинных срабатываний</text>')
    parts.append(
        f'<text x="{ml + 12}" y="{mt + h - 34}" class="leg">LC vs HD: AUC {auc_p:.3f}</text>')
    parts.append(
        f'<text x="{ml + 12}" y="{mt + h - 18}" class="leg" fill="{MUTED}">'
        f'I–II vs HD: AUC {auc_e:.3f}</text>')
    return "".join(parts) + "</svg>"


def svg_controls(control_auc, auc_k, size=360):
    items = [("HERV-K HML-2", auc_k, True)] + \
            [(f, a, False) for f, a in control_auc.items()]
    height = size - 60
    ml, mr, mt, mb = 84, 44, 8, 30
    w = size - ml - mr
    row_h = (height - mt - mb) / max(len(items), 1)
    lo, hi = 0.4, 1.0

    def x(v):
        return ml + (min(max(v, lo), hi) - lo) / (hi - lo) * w

    parts = [f'<svg class="chart" viewBox="0 0 {size} {height}" role="img" '
             f'aria-label="AUC: HERV-K против TE-семейств-контролей">']
    for g in (0.5, 0.75, 1.0):
        parts.append(f'<line x1="{x(g):.1f}" y1="{mt}" x2="{x(g):.1f}" '
                     f'y2="{mt + row_h * len(items)}" stroke="{GRID}" '
                     f'stroke-width="1"/>')
        parts.append(f'<text x="{x(g):.1f}" y="{mt + row_h * len(items) + 16}" '
                     f'class="ax" text-anchor="middle">{g:g}</text>')
    for i, (name, auc, primary) in enumerate(items):
        y = mt + i * row_h + row_h * 0.2
        bh = row_h * 0.52
        color = ACCENT if primary else FAINT
        parts.append(f'<text x="{ml - 8}" y="{y + bh - 2:.1f}" class="ax" '
                     f'text-anchor="end">{name}</text>')
        parts.append(f'<rect x="{ml}" y="{y:.1f}" width="{max(x(auc) - ml, 1):.1f}" '
                     f'height="{bh:.1f}" fill="{color}" rx="2"/>')
        parts.append(f'<text x="{x(auc) + 6:.1f}" y="{y + bh - 2:.1f}" class="val" '
                     f'fill="{INK if primary else MUTED}">{auc:.3f}</text>')
    return "".join(parts) + "</svg>"


def svg_loci(loci, size=920, height=250):
    ml, mr, mt, mb = 40, 12, 12, 44
    w = size - ml - mr
    h = height - mt - mb
    vals = [-np.log10(max(l["fdr"], 1e-12)) for l in loci]
    vmax = max(max(vals), 1.5) * 1.1
    bw = w / max(len(loci), 1) * 0.62

    parts = [f'<svg class="chart" viewBox="0 0 {size} {height}" role="img" '
             f'aria-label="Значимость локусов HML-2 (FDR)">']
    for g in np.linspace(0, vmax, 4):
        y = mt + h - g / vmax * h
        parts.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{ml + w}" y2="{y:.1f}" '
                     f'stroke="{GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{ml - 6}" y="{y + 4:.1f}" class="ax" '
                     f'text-anchor="end">{g:.1f}</text>')
    for thr, dash in ((1.301, "5 3"), (1.0, "2 3")):
        y = mt + h - thr / vmax * h
        parts.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{ml + w}" y2="{y:.1f}" '
                     f'stroke="{MUTED}" stroke-width="1" stroke-dasharray="{dash}"/>')
    for i, (loc, v) in enumerate(zip(loci, vals)):
        cx = ml + (i + 0.5) * w / len(loci)
        bh = v / vmax * h
        color = ACCENT if loc["fdr"] < 0.05 else FAINT
        parts.append(f'<rect x="{cx - bw / 2:.1f}" y="{mt + h - bh:.1f}" '
                     f'width="{bw:.1f}" height="{bh:.1f}" fill="{color}" rx="1.5">'
                     f'<title>{loc["name"]}: FDR {loc["fdr"]:.3g}</title></rect>')
        short = loc["name"].split("_")[-1]
        parts.append(f'<text x="{cx:.1f}" y="{mt + h + 15}" class="ax" '
                     f'text-anchor="middle">{short}</text>')
    parts.append(f'<text x="{ml + w / 2:.0f}" y="{height - 6}" class="ax" '
                 f'text-anchor="middle">локусы HML-2 (по возрастанию FDR)</text>')
    parts.append(f'<text x="12" y="{mt + h / 2:.0f}" class="ax" text-anchor="middle" '
                 f'transform="rotate(-90 12 {mt + h / 2:.0f})">−log10(FDR)</text>')
    parts.append(f'<text x="{ml + w - 4}" y="{mt + h - 1.301 / vmax * h - 6:.1f}" '
                 f'class="ax" text-anchor="end">FDR 0.05</text>')
    return "".join(parts) + "</svg>"


# ------------------------------------------------------------------ шаблон ---

CSS = """
:root { color-scheme: light; }
* { box-sizing: border-box; }
body { margin: 0; background: #f6f6f3; color: #1c1c1a;
  font: 15px/1.55 "Segoe UI", system-ui, -apple-system, Roboto, sans-serif; }
a { color: #0f6e63; }
a:focus-visible { outline: 2px dashed #0f6e63; outline-offset: 2px; }
.wrap { max-width: 1120px; margin: 0 auto; padding: 24px 20px 48px; }
.top { display: flex; flex-wrap: wrap; gap: 16px; justify-content: space-between;
  align-items: flex-end; padding: 8px 0 20px; border-bottom: 1px solid #e4e3dd; }
h1 { font-size: 22px; line-height: 1.25; margin: 0 0 6px; font-weight: 650; }
.sub { color: #6f6f68; margin: 0; }
.meta { color: #6f6f68; font-size: 13px; text-align: right; }
.badge { display: inline-block; border: 1px solid #d8d6cc; border-radius: 999px;
  padding: 3px 12px; font-size: 12.5px; color: #6f6f68; background: #fff; }
.notice { margin: 20px 0; padding: 12px 16px; background: #f6efdf;
  border: 1px solid #e6d7b4; border-radius: 6px; color: #5c4a1e; font-size: 14px; }
.panel { background: #fff; border: 1px solid #e4e3dd; border-radius: 6px;
  padding: 20px; margin: 20px 0; }
h2 { font-size: 15px; font-weight: 650; margin: 0 0 14px; }
.verdict { display: flex; flex-wrap: wrap; gap: 24px; align-items: flex-start; }
.verdict-word { font-size: 34px; font-weight: 700; line-height: 1.1;
  letter-spacing: 0.01em; }
.verdict-sub { color: #6f6f68; font-size: 13.5px; margin-top: 4px; }
.conditions { list-style: none; margin: 0; padding: 0; flex: 1 1 320px;
  min-width: 280px; }
.conditions li { display: flex; gap: 10px; padding: 5px 0;
  border-bottom: 1px solid #efeee9; font-size: 14px; }
.conditions li:last-child { border-bottom: 0; }
.mark { font-weight: 700; }
.stats { display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); }
.stat { padding: 4px 18px; border-left: 1px solid #e4e3dd; }
.stat:first-child { border-left: 0; padding-left: 0; }
.stat .v { font-size: 28px; font-weight: 650; font-variant-numeric: tabular-nums;
  line-height: 1.2; }
.stat .l { color: #6f6f68; font-size: 12.5px; }
.stat .c { color: #6f6f68; font-size: 12px; font-variant-numeric: tabular-nums; }
.cols { display: grid; grid-template-columns: repeat(auto-fit, minmax(330px, 1fr));
  gap: 20px; }
.chart { width: 100%; height: auto; display: block; }
.ax { font-size: 11px; fill: #6f6f68; }
.val { font-size: 12px; font-weight: 600; font-variant-numeric: tabular-nums; }
.leg { font-size: 12.5px; fill: #0f6e63; font-weight: 600; }
table { border-collapse: collapse; width: 100%; font-size: 14px; }
th, td { text-align: left; padding: 8px 10px; border-bottom: 1px solid #efeee9; }
th { color: #6f6f68; font-weight: 600; font-size: 12.5px; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
.flow { display: flex; flex-wrap: wrap; gap: 8px; align-items: center;
  font-size: 13px; color: #6f6f68; }
.flow b { font-weight: 600; color: #1c1c1a; background: #f0efe9;
  border: 1px solid #e4e3dd; border-radius: 4px; padding: 4px 10px; }
.methods { margin: 0; padding-left: 18px; font-size: 14px; }
.methods li { margin: 4px 0; }
footer { margin-top: 28px; padding-top: 16px; border-top: 1px solid #e4e3dd;
  color: #6f6f68; font-size: 13px; }
footer p { margin: 6px 0; }
@media (max-width: 640px) {
  .stat { border-left: 0; padding-left: 0; }
  .stats { grid-template-columns: 1fr 1fr; }
  .meta { text-align: left; }
}
"""


def render_demo_html(data: dict) -> str:
    m = data["metrics"]
    v = m["verdict"]
    vname = VERDICT_RU.get(v["verdict"], v["verdict"])
    vcolor = VERDICT_COLOR.get(v["verdict"], "#1c1c1a")
    vtint = VERDICT_TINT.get(v["verdict"], "#f0efe9")
    auc = m["auc"]
    auc_ci = m["auc_ci"]
    auc_e = m.get("auc_early_vs_ctrl")
    auc_e_ci = m.get("auc_early_ci") or [0, 0]

    def cond(ok, text):
        mark = "✓" if ok else "✗"
        return (f'<li><span class="mark" aria-hidden="true">{mark}</span>'
                f'<span>{text}</span></li>')

    g = data["thresholds"]["green"]
    conditions = "".join([
        cond(auc >= g["auc_min"], f"AUC ≥ {g['auc_min']} — сейчас {auc:.3f}"),
        cond(auc_ci[0] > g["auc_ci_lower_min"],
             f"нижняя граница 95% CI > {g['auc_ci_lower_min']} — сейчас {auc_ci[0]:.3f}"),
        cond(m["adjusted_p"] < g["adjusted_pval_max"],
             f"эффект после поправки на конфаундеры: p = {m['adjusted_p']:.3g}"),
        cond(m["n_loci_fdr05"] >= g["significant_loci_min"],
             f"локусов с FDR < {g['significant_loci_fdr_max']} ≥ "
             f"{g['significant_loci_min']} — сейчас {m['n_loci_fdr05']}"),
    ])
    reasons = "".join(f"<li>{r}</li>" for r in v.get("reasons", []))

    stats = [
        (f"{auc:.3f}", "AUC, LC vs HD (семейство HML-2)",
         f"95% CI {auc_ci[0]:.3f}–{auc_ci[1]:.3f}"),
        (f"{auc_e:.3f}" if auc_e is not None else "—",
         "AUC, стадии I–II vs HD",
         f"95% CI {auc_e_ci[0]:.3f}–{auc_e_ci[1]:.3f}" if auc_e is not None else ""),
        (f"{m['adjusted_p']:.3g}", "p после поправки на конфаундеры",
         ", ".join(m.get("covariates_used", [])[:6])),
        (str(m["n_loci_fdr05"]), "локусов с FDR < 0.05",
         f"ещё {m['n_loci_fdr10']} с FDR < 0.1"),
        (f"{m['mapping']['median_multi_fraction']:.2f}",
         "медиана доли мультимаппящихся",
         f"мин. глубина {m['mapping']['min_total_mapped'] / 1e6:.1f} млн ридов"),
    ]
    stats_html = "".join(
        f'<div class="stat"><div class="v">{val}</div>'
        f'<div class="l">{lab}</div><div class="c">{sub}</div></div>'
        for val, lab, sub in stats)

    rows = [
        ("Рак лёгкого (LC)", str(m["n_case"]), "случаи, основное сравнение"),
        ("Из них стадии I–II", str(m["n_early"]) if m["n_early"] is not None else "—",
         "отдельный эндпоинт ранней детекции"),
        ("Здоровые доноры (HD)", str(m["n_ctrl"]), "контроль"),
        ("Другие раки", str(m["n_other"]), "проверка специфичности"),
    ]
    table = "".join(f"<tr><td>{a}</td><td class='num'>{b}</td><td>{c}</td></tr>"
                    for a, b, c in rows)

    report_link = "../results/demo/results/report.md"
    generated = datetime.date.today().isoformat()
    return f"""<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>HERV-K в плазме · MVP-дашборд</title>
<style>{CSS}</style>
</head>
<body>
<div class="wrap">
<header class="top">
  <div>
    <h1>Раннее выявление аденокарциномы лёгкого по HERV-K в плазме</h1>
    <p class="sub">MVP-дашборд: полный конвейер жидкой биопсии, от матриц счётчиков до вердикта</p>
  </div>
  <div class="meta">
    <div class="badge">демо на синтетических данных</div>
    <div>seed 20261107 · сгенерировано {generated}</div>
  </div>
</header>

<div class="notice">
  Данные этой страницы синтетические: симуляция когорт с размерами GSE174302
  (35 LC, 46 HD, 149 других раков) с заранее заданным эффектом. Это
  демонстрация пайплайна и системы вердикта, а не биомедицинский результат.
  Реальный запуск — GSE174302 (Chen et al., eLife 2022) через Snakemake.
</div>

<main>
<section class="panel" style="background:{vtint};border-color:{vcolor}22">
  <h2>Вердикт по предрегистрации</h2>
  <div class="verdict">
    <div>
      <div class="verdict-word" style="color:{vcolor}">{vname}</div>
      <div class="verdict-sub">модификатор специфичности: {MODIFIER_RU.get(v['modifier'], v['modifier'])}</div>
    </div>
    <ul class="conditions">{conditions}</ul>
  </div>
  <p class="verdict-sub">Обоснование: {"; ".join(v.get("reasons", []))}.</p>
</section>

<section class="panel">
  <h2>Ключевые метрики</h2>
  <div class="stats">{stats_html}</div>
</section>

<div class="cols">
  <section class="panel">
    <h2>ROC-кривые: случаи против здоровых</h2>
    {svg_roc(data["roc_primary"], data["roc_early"], auc, auc_e or 0.5)}
  </section>
  <section class="panel">
    <h2>HERV-K против TE-семейств-контролей</h2>
    {svg_controls(m.get("control_te_auc") or {}, auc)}
    <p class="sub" style="font-size:13px">Если бы контроли росли так же, сигнал был бы
    неспецифичным для HERV-K.</p>
  </section>
</div>

<section class="panel">
  <h2>Локусный уровень HML-2</h2>
  {svg_loci(data["loci"])}
</section>

<div class="cols">
  <section class="panel">
    <h2>Когорты демо</h2>
    <table>
      <thead><tr><th>Группа</th><th style="text-align:right">n</th><th>Роль</th></tr></thead>
      <tbody>{table}</tbody>
    </table>
  </section>
  <section class="panel">
    <h2>Конвейер</h2>
    <div class="flow">
      <b>SRA</b> → <b>cutadapt</b> → <b>HISAT2</b> → <b>Telescope / featureCounts</b>
      → <b>ядро анализа</b> → <b>отчёт</b>
    </div>
    <h2 style="margin-top:18px">Методы</h2>
    <ul class="methods">
      <li>Нормировка: RPM по глубине библиотеки, масштаб по ERCC</li>
      <li>AUC + стратифицированный bootstrap (2000) и DeLong</li>
      <li>Скорректированная логистическая регрессия: HERV-K + прокси клеточного состава + центр</li>
      <li>Локусы: Mann-Whitney + BH-FDR; контроли: HERV-W, HERV-H, Alu</li>
      <li>Пороги вердикта зафиксированы заранее (предрегистрация)</li>
    </ul>
  </section>
</div>
</main>

<footer>
  <p>Источники:
    <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174302">GSE174302</a> ·
    <a href="https://elifesciences.org/articles/75181">Chen et al., eLife 2022</a> ·
    <a href="https://doi.org/10.3389/fimmu.2026.1782414">Bu et al., Front Immunol 2026</a> ·
    <a href="https://github.com/mlbendall/telescope">Telescope</a>
  </p>
  <p>Полный текстовый отчёт: <a href="{report_link}">results/demo/results/report.md</a> ·
  воспроизведение: <code>python -m src.run_demo</code></p>
</footer>
</div>
</body>
</html>
"""


# ------------------------------------------------------------------- запуск ---

def main():
    demo_dir = REPO / "results" / "demo"
    if demo_dir.exists():
        shutil.rmtree(demo_dir)
    build_demo_inputs(demo_dir)

    old_cwd = Path.cwd()
    try:
        os.chdir(demo_dir)
        analysis_main()
        report_main()
    finally:
        os.chdir(old_cwd)

    data = compute_demo_data(demo_dir)
    out = REPO / "docs" / "demo.html"
    out.parent.mkdir(exist_ok=True)
    out.write_text(render_demo_html(data), encoding="utf-8")

    m = data["metrics"]
    print(f"docs/demo.html готов: AUC={m['auc']:.3f} "
          f"(I-II vs HD {m['auc_early_vs_ctrl']:.3f}), "
          f"вердикт={m['verdict']['verdict']}")


if __name__ == "__main__":
    main()
