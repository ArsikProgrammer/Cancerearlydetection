import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.quant.parse import read_depth_file, read_featurecounts, read_telescope_counts
from src.run_analysis import bh_fdr

REPO = Path(__file__).resolve().parents[1]


def test_bh_fdr_matches_reference_example():
    p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205]
    expected = [0.008, 0.032, 0.0672, 0.0672, 0.0672, 0.08, 0.08457142857142857, 0.205]
    assert np.allclose(bh_fdr(p), expected)


def test_bh_fdr_monotone_and_dominates_p():
    rng = np.random.default_rng(0)
    p = rng.uniform(size=20)
    fdr = bh_fdr(p)
    order = np.argsort(p)
    assert np.all(np.diff(fdr[order]) >= -1e-12)
    assert np.all(fdr >= p - 1e-12)
    assert np.all(fdr <= 1.0)


def test_read_telescope_counts_final_count(tmp_path):
    f = tmp_path / "s.tsv"
    f.write_text("# telescope report\ntranscript\tfinal_count\tinit_aligned\n"
                 "1p36.21b\t12\t20\n1q21.3\t7\t9\n")
    s = read_telescope_counts(str(f))
    assert s["1p36.21b"] == 12
    assert s["1q21.3"] == 7


def test_read_telescope_counts_drops_sentinel_rows(tmp_path):
    f = tmp_path / "s.tsv"
    f.write_text("transcript\tfinal_count\n__no_feature\t276713\n"
                 "__ambiguous\t11\n1q21.3\t7\n")
    s = read_telescope_counts(str(f))
    assert list(s.index) == ["1q21.3"]
    assert s["1q21.3"] == 7


def test_read_telescope_counts_column_fallback_and_explicit(tmp_path):
    f = tmp_path / "s.tsv"
    f.write_text("transcript\tcount\nA\t5\n")
    assert read_telescope_counts(str(f))["A"] == 5

    f2 = tmp_path / "s2.tsv"
    f2.write_text("transcript\tmy_col\nA\t3\n")
    assert read_telescope_counts(str(f2), column="my_col")["A"] == 3

    f3 = tmp_path / "s3.tsv"
    f3.write_text("transcript\tother\nA\t1\n")
    with pytest.raises(ValueError):
        read_telescope_counts(str(f3))


def test_read_depth_file(tmp_path):
    f = tmp_path / "d.tsv"
    f.write_text("metric\tvalue\nuniquely_mapped\t800\nmulti_mapped\t200\n"
                 "total_mapped\t1000\n")
    d = read_depth_file(str(f))
    assert d["total_mapped"] == 1000.0
    assert d["multi_mapped"] == 200.0


def test_read_featurecounts(tmp_path):
    f = tmp_path / "fc.tsv"
    f.write_text("# Program:featureCounts\n"
                 "Geneid\tChr\tStart\tEnd\tStrand\tLength\t/path/a.bam\t/path/b.bam\n"
                 "G1\t1\t1\t10\t+\t10\t5\t7\nG2\t1\t20\t30\t+\t11\t0\t3\n")
    df = read_featurecounts(str(f))
    assert list(df.columns) == ["/path/a.bam", "/path/b.bam"]
    assert df.loc["G1", "/path/a.bam"] == 5
    assert df.loc["G2", "/path/b.bam"] == 3


def test_read_featurecounts_requires_geneid(tmp_path):
    f = tmp_path / "bad.tsv"
    f.write_text("id\tcount\nx\t1\n")
    with pytest.raises(ValueError):
        read_featurecounts(str(f))


def test_end_to_end(tmp_path, monkeypatch):
    import src.run_analysis
    import src.run_report
    from src.sim import simulate_counts

    d = simulate_counts(n_case=20, n_ctrl=20, n_other=10, n_loci=20,
                        effect_loci=8, effect=1.5, other_effect=0.3, seed=3)
    ids = list(d["hml2_loci"].columns)

    (tmp_path / "config").mkdir()
    (tmp_path / "results" / "counts" / "telescope").mkdir(parents=True)
    (tmp_path / "results" / "depth").mkdir()
    shutil.copy(REPO / "config" / "preregistration.yaml",
                tmp_path / "config" / "preregistration.yaml")

    cohorts = ["lung_cancer"] * 20 + ["healthy"] * 20 + ["colorectal"] * 10
    stages = ["I-II"] * 10 + ["III-IV"] * 10 + [""] * 30
    pd.DataFrame({
        "sample_id": ids, "srr": ids, "cohort": cohorts,
        "center": d["centers"].values, "stage": stages,
    }).to_csv(tmp_path / "config" / "samples.tsv", sep="\t", index=False)

    # выдача Telescope (актуальный формат: колонка final_count)
    for s in ids:
        rows = ["# telescope report", "transcript\tfinal_count"]
        rows += [f"{loc}\t{int(c)}" for loc, c in d["hml2_loci"][s].items()]
        (tmp_path / "results" / "counts" / "telescope" / f"{s}.tsv").write_text(
            "\n".join(rows) + "\n")

    # матрицы featureCounts: семейства TE + ERCC и гены-прокси
    fam = pd.concat([d["control_te"],
                     pd.DataFrame([d["ercc"]], index=["ERCC-00002"])])
    inf = pd.DataFrame(
        np.random.default_rng(0).poisson(50.0, size=(2, len(ids))),
        index=["IL6", "S100A8"], columns=ids)
    gene = pd.concat([d["genes"], inf])
    for name, mat in [("family_counts", fam), ("gene_counts", gene)]:
        df = mat.reset_index().rename(columns={"index": "Geneid"})
        for col in ("Chr", "Start", "End", "Strand", "Length"):
            df[col] = 0
        df.to_csv(tmp_path / "results" / "counts" / f"{name}.tsv",
                  sep="\t", index=False)

    # глубина библиотек (run_hisat2.sh: уникальные + мультимаппирующиеся по NH)
    for s in ids:
        total = int(d["aligned_reads"][s])
        multi = total // 5
        (tmp_path / "results" / "depth" / f"{s}.tsv").write_text(
            f"metric\tvalue\nuniquely_mapped\t{total - multi}\n"
            f"multi_mapped\t{multi}\ntotal_mapped\t{total}\n")

    monkeypatch.chdir(tmp_path)
    src.run_analysis.main()
    metrics = json.loads((tmp_path / "results" / "metrics.json").read_text(encoding="utf-8"))

    assert metrics["auc"] > 0.75
    assert metrics["auc_early_vs_ctrl"] > 0.75
    assert metrics["verdict"]["verdict"] in {"green", "yellow", "red"}
    assert set(metrics["control_te_auc"]) == {"HERV-W", "HERV-H", "Alu"}
    assert abs(metrics["mapping"]["median_multi_fraction"] - 0.2) < 1e-3
    assert metrics["qc_flags"] == []
    assert "neutrophil" in metrics["covariates_used"]
    assert "inflammation" in metrics["covariates_used"]

    src.run_report.main()
    report = (tmp_path / "results" / "report.md").read_text(encoding="utf-8")
    assert "Вердикт" in report
    assert "I–II против HD" in report
