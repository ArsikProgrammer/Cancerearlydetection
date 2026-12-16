"""AUC и доверительные интервалы (bootstrap и DeLong)."""
import numpy as np


def roc_auc(scores, labels) -> float:
    """AUC через U-статистику Манна-Уитни (средние ранги при ties)."""
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    if set(np.unique(labels)) != {0, 1}:
        raise ValueError("labels должен содержать оба класса: 0 и 1")
    x = scores[labels == 1]
    y = scores[labels == 0]
    all_scores = np.concatenate([x, y])
    order = all_scores.argsort(kind="mergesort")
    ranks = np.empty(len(all_scores), dtype=float)
    ranks[order] = np.arange(1, len(all_scores) + 1, dtype=float)
    # средние ранги при равных значениях
    sorted_scores = all_scores[order]
    i = 0
    while i < len(sorted_scores):
        j = i
        while j + 1 < len(sorted_scores) and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = ranks[order[i:j + 1]].mean()
        i = j + 1
    r_x = ranks[:len(x)].sum()
    u = r_x - len(x) * (len(x) + 1) / 2
    return u / (len(x) * len(y))


def _midrank_kernel(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """k[i, j] = 1 если a[i] > b[j], 0.5 при равенстве, 0 если меньше."""
    k = (a[:, None] > b[None, :]).astype(float)
    k += 0.5 * (a[:, None] == b[None, :])
    return k


def delong_auc_ci(scores, labels, alpha: float = 0.95):
    """AUC и CI по методу DeLong (placement values)."""
    from scipy.stats import norm

    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    x = scores[labels == 1]
    y = scores[labels == 0]
    m, n = len(x), len(y)
    if m == 0 or n == 0:
        raise ValueError("нужны оба класса")
    v10 = _midrank_kernel(x, y).mean(axis=1)  # доля контролей ниже случая
    v01 = _midrank_kernel(x, y).mean(axis=0)  # доля случаев выше контроля
    auc = v10.mean()
    var = v10.var(ddof=1) / m + v01.var(ddof=1) / n
    z = norm.ppf(1 - (1 - alpha) / 2)
    half = z * np.sqrt(var)
    return float(auc), float(max(0.0, auc - half)), float(min(1.0, auc + half))


def bootstrap_auc_ci(scores, labels, n_boot: int = 2000, alpha: float = 0.95,
                     seed: int = 0):
    """Стратифицированный bootstrap CI (ресемплинг внутри каждого класса)."""
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    x = scores[labels == 1]
    y = scores[labels == 0]
    rng = np.random.default_rng(seed)
    aucs = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        xb = rng.choice(x, size=len(x), replace=True)
        yb = rng.choice(y, size=len(y), replace=True)
        aucs[i] = roc_auc(np.concatenate([xb, yb]),
                          np.concatenate([np.ones(len(xb), int), np.zeros(len(yb), int)]))
    lo, hi = np.quantile(aucs, [(1 - alpha) / 2, 1 - (1 - alpha) / 2])
    return float(roc_auc(scores, labels)), float(lo), float(hi)
