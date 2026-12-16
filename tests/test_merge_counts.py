import importlib.util
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]


def _load_merge_counts():
    spec = importlib.util.spec_from_file_location(
        "merge_counts", REPO / "workflow" / "scripts" / "merge_counts.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_merge_counts_outer_join_fills_zero(tmp_path, monkeypatch):
    mod = _load_merge_counts()
    (tmp_path / "a.tsv").write_text(
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\ta.bam\n"
        "G1\t0\t0\t0\t0\t0\t5\nG2\t0\t0\t0\t0\t0\t7\n")
    (tmp_path / "b.tsv").write_text(
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\tb.bam\n"
        "G1\t0\t0\t0\t0\t0\t3\nG3\t0\t0\t0\t0\t0\t9\n")
    out = tmp_path / "out.tsv"
    monkeypatch.setattr(sys, "argv", ["merge_counts.py", str(out),
                                      str(tmp_path / "a.tsv"), str(tmp_path / "b.tsv")])
    mod.main()
    df = pd.read_csv(out, sep="\t").set_index("Geneid")
    assert list(df.columns) == ["a.bam", "b.bam"]
    assert df.loc["G1", "a.bam"] == 5 and df.loc["G1", "b.bam"] == 3
    assert df.loc["G2", "b.bam"] == 0
    assert df.loc["G3", "a.bam"] == 0
