import numpy as np
import pandas as pd

from src.analysis.confounders import adjusted_effect, fit_logistic


def _simulate(n=400, coef=1.5, seed=7):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    eta = coef * x + 0.5 * z
    p = 1 / (1 + np.exp(-eta))
    y = rng.binomial(1, p)
    return x, z, y


def test_logistic_recovers_coefficient():
    x, z, y = _simulate()
    fit = fit_logistic(np.column_stack([x, z]), y)
    assert np.isclose(fit["coef"][1], 1.5, atol=0.35)
    assert fit["p"][1] < 0.01  # значимый эффект
    assert fit["p"][2] < 0.05


def test_logistic_null_effect_not_significant():
    rng = np.random.default_rng(11)
    n = 300
    x = rng.normal(size=n)
    y = rng.binomial(1, 0.5, size=n)  # независимо от x
    fit = fit_logistic(x, y)
    assert fit["p"][1] > 0.01


def test_adjusted_effect_with_covariates():
    rng = np.random.default_rng(5)
    n = 300
    feat = pd.Series(rng.normal(size=n), index=[f"s{i}" for i in range(n)])
    conf = pd.Series(rng.normal(size=n), index=feat.index)
    eta = 1.2 * feat + 1.0 * conf
    y = pd.Series(rng.binomial(1, 1 / (1 + np.exp(-eta))), index=feat.index, name="case")
    cov = pd.DataFrame({"conf": conf})
    res = adjusted_effect(feat, y, cov)
    assert res["coef"] > 0.5
    assert res["p"] < 0.05
    assert res["covariates"] == ["conf"]
