import numpy as np
import pandas as pd
import pytest

from src.analysis.normalize import apply_scale, ercc_scale_factors, log_transform, rpm


def test_rpm_sums_to_million():
    counts = pd.DataFrame({"s1": [1, 3], "s2": [4, 0]}, index=["a", "b"])
    r = rpm(counts)
    assert np.allclose(r.sum(axis=0), 1e6)
    assert np.isclose(r.loc["a", "s1"], 250000.0)


def test_rpm_zero_depth_raises():
    counts = pd.DataFrame({"s1": [0, 0]})
    with pytest.raises(ValueError):
        rpm(counts)


def test_rpm_with_external_depth():
    counts = pd.DataFrame({"s1": [1, 3], "s2": [4, 0]}, index=["a", "b"])
    depth = pd.Series({"s1": 8.0, "s2": 8.0})
    r = rpm(counts, depth)
    assert np.allclose(r.sum(axis=0), 5e5)
    assert np.isclose(r.loc["a", "s1"], 125000.0)


def test_rpm_missing_depth_raises():
    counts = pd.DataFrame({"s1": [1, 3]})
    with pytest.raises(ValueError):
        rpm(counts, pd.Series({"s2": 8.0}))


def test_ercc_scaling():
    ercc = pd.Series({"s1": 1000.0, "s2": 1000.0, "s3": 500.0})
    sf = ercc_scale_factors(ercc)
    assert np.isclose(sf["s3"], 2.0)  # недобор сигнала -> множитель больше
    assert np.isclose(sf["s1"], 1.0)


def test_ercc_scaling_with_depth():
    ercc = pd.Series({"s1": 1000.0, "s2": 500.0, "s3": 2000.0})
    depth = pd.Series({"s1": 10000.0, "s2": 10000.0, "s3": 20000.0})
    sf = ercc_scale_factors(ercc, depth)
    # удельное содержание ERCC: 0.1, 0.05, 0.1 (медиана 0.1)
    assert np.isclose(sf["s1"], 1.0)
    assert np.isclose(sf["s2"], 2.0)
    assert np.isclose(sf["s3"], 1.0)


def test_apply_scale_and_log():
    df = pd.DataFrame({"s1": [1.0, 3.0]}, index=["a", "b"])
    scaled = apply_scale(df, pd.Series({"s1": 2.0}))
    assert np.allclose(scaled["s1"], [2.0, 6.0])
    lg = log_transform(scaled)
    assert np.allclose(lg["s1"], np.log1p([2.0, 6.0]))
