import numpy as np

from src.sim import simulate_counts


def test_sim_shapes_and_labels():
    d = simulate_counts(n_case=35, n_ctrl=46, n_other=149, n_loci=20, seed=1)
    n = 35 + 46 + 149
    assert d["hml2_loci"].shape == (20, n)
    assert d["control_te"].shape[1] == n
    assert d["labels"].sum() == 35
    assert d["is_other"].sum() == 149
    assert (d["hml2_loci"].values >= 0).all()
    assert (d["ercc"] > 0).all()


def test_sim_effect_is_detectable():
    from src.analysis.auc_ci import roc_auc

    d = simulate_counts(n_case=35, n_ctrl=46, n_other=0, effect=1.2, seed=2)
    score = d["hml2_loci"].loc[[f"HML2_locus_{i:02d}" for i in range(1, 9)]].sum(axis=0)
    labels = d["labels"]
    keep = d["is_other"] == 0
    auc = roc_auc(score[keep], labels[keep])
    assert auc > 0.8  # заданный эффект должен детектироваться


def test_sim_reproducible():
    a = simulate_counts(seed=42)
    b = simulate_counts(seed=42)
    assert np.array_equal(a["hml2_loci"].values, b["hml2_loci"].values)
