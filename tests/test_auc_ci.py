import numpy as np
import pytest

from src.analysis.auc_ci import bootstrap_auc_ci, delong_auc_ci, roc_auc


def test_auc_perfect_separation():
    assert roc_auc([3.0, 4.0, 5.0, 0.0, 1.0, 2.0], [1, 1, 1, 0, 0, 0]) == 1.0


def test_auc_all_ties_is_half():
    assert np.isclose(roc_auc([1.0, 1.0, 1.0, 1.0], [1, 1, 0, 0]), 0.5)


def test_auc_hand_computed():
    # случаи [2, 4], контроли [1, 3]: пары: 2>1 (1), 2>3 (0), 4>1 (1), 4>3 (1) -> 3/4
    assert np.isclose(roc_auc([2.0, 4.0, 1.0, 3.0], [1, 1, 0, 0]), 0.75)


def test_bootstrap_ci_brackets_true_auc():
    rng = np.random.default_rng(1)
    x = rng.normal(1.0, 1.0, 60)
    y = rng.normal(0.0, 1.0, 60)
    scores = np.concatenate([x, y])
    labels = np.concatenate([np.ones(60, int), np.zeros(60, int)])
    auc, lo, hi = bootstrap_auc_ci(scores, labels, n_boot=500, seed=2)
    assert lo <= auc <= hi
    assert auc > 0.7  # явный сигнал в симуляции


def test_delong_ci_sane():
    scores = np.array([3.0, 4.0, 5.0, 0.0, 1.0, 2.0])
    labels = np.array([1, 1, 1, 0, 0, 0])
    auc, lo, hi = delong_auc_ci(scores, labels)
    assert np.isclose(auc, 1.0)
    assert 0.0 <= lo <= hi <= 1.0


def test_auc_requires_both_classes():
    with pytest.raises(ValueError):
        roc_auc([1.0, 2.0], [1, 1])
