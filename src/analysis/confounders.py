"""Скорректированная логистическая регрессия (IRLS) и поправка на конфаундеры."""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm


def fit_logistic(X, y, max_iter: int = 100, tol: float = 1e-8, ridge: float = 1e-6):
    """Логистическая регрессия через IRLS.

    X: массив (n x p) без свободного члена (он добавляется автоматически).
    y: бинарный вектор.
    Возвращает dict: coef, se, z, p (Wald), n_iter, converged.
    converged=False означает, что IRLS не сошёлся (например, полное разделение
    классов на малой выборке) — Wald-статистики в этом случае ненадёжны.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    X = np.column_stack([np.ones(len(X)), X])
    beta = np.zeros(X.shape[1])
    eye = np.eye(X.shape[1])
    step = np.full(X.shape[1], np.inf)
    it = 0
    for it in range(max_iter):
        p = expit(X @ beta)
        w = np.clip(p * (1 - p), 1e-10, None)
        grad = X.T @ (y - p)
        hess = (X * w[:, None]).T @ X + ridge * eye
        step = np.linalg.solve(hess, grad)
        beta = beta + step
        if np.max(np.abs(step)) < tol:
            break
    converged = bool(np.max(np.abs(step)) < tol)
    cov = np.linalg.pinv(hess)
    se = np.sqrt(np.abs(np.diag(cov)))
    z = beta / se
    pv = 2 * (1 - norm.cdf(np.abs(z)))
    return {"coef": beta, "se": se, "z": z, "p": pv,
            "n_iter": it + 1, "converged": converged}


def adjusted_effect(feature: pd.Series, outcome: pd.Series,
                    covariates: pd.DataFrame, feature_name: str = "HERV-K"):
    """Логистическая регрессия outcome ~ feature + covariates.

    Возвращает dict по признаку: coef, se, p (Wald) и полный fit.
    """
    X = pd.concat([feature.rename(feature_name), covariates], axis=1).astype(float)
    X = X.loc[outcome.index]
    fit = fit_logistic(X.values, outcome.values)
    names = ["intercept"] + list(X.columns)
    idx = names.index(feature_name)
    return {
        "feature": feature_name,
        "coef": float(fit["coef"][idx]),
        "se": float(fit["se"][idx]),
        "z": float(fit["z"][idx]),
        "p": float(fit["p"][idx]),
        "converged": fit["converged"],
        "fit": fit,
        "covariates": list(covariates.columns),
    }
