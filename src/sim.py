"""Синтетические данные для офлайн-тестов: матрицы счётчиков cfRNA-seq."""
import numpy as np
import pandas as pd

HML2_LOCI = [f"HML2_locus_{i:02d}" for i in range(1, 21)]
CONTROL_TE = ["HERV-W", "HERV-H", "Alu"]
CELL_PROXY_GENES = ["DEFA1", "CEACAM8", "FCGR3B", "MPO", "PF4", "PPBP",
                    "HBB", "HBA1", "AHSP", "LYZ", "CD14", "CD3D", "MS4A1"]


def simulate_counts(n_case: int = 35, n_ctrl: int = 46, n_other: int = 149,
                    n_loci: int = 20, effect_loci: int = 8, effect: float = 1.2,
                    other_effect: float = 0.3, seed: int = 20261107) -> dict:
    """Модель: NB-счётчики, глубина логнормальна, часть локусов HML-2 повышена у случаев.

    effect — log2-множитель на эффектных локусах у случаев;
    other_effect — пропорция эффекта у других раков (пан-раковая компонента).
    """
    rng = np.random.default_rng(seed)
    n = n_case + n_ctrl + n_other
    labels = np.array([1] * n_case + [0] * n_ctrl + [0] * n_other)
    is_other = np.array([0] * n_case + [0] * n_ctrl + [1] * n_other)
    samples = [f"S{i:03d}" for i in range(n)]

    depth = rng.lognormal(mean=13.5, sigma=0.4, size=n)  # базовая глубина
    base = rng.gamma(shape=2.0, scale=3.0, size=n_loci)

    counts = np.zeros((n_loci, n), dtype=int)
    for j in range(n_loci):
        lam = base[j] * depth / 1e5
        if j < effect_loci:
            lam = lam * np.where(labels == 1, 2 ** effect,
                                 np.where(is_other == 1, 2 ** (effect * other_effect), 1.0))
        counts[j, :] = rng.negative_binomial(2.0, 2.0 / (2.0 + lam))

    ctrl_counts = np.zeros((len(CONTROL_TE), n), dtype=int)
    for j in range(len(CONTROL_TE)):
        lam = rng.gamma(2.0, 4.0) * depth / 1e5
        ctrl_counts[j, :] = rng.negative_binomial(2.0, 2.0 / (2.0 + lam))

    genes = rng.gamma(shape=2.0, scale=20.0, size=(len(CELL_PROXY_GENES), n))
    genes = rng.poisson(genes * depth / 1e5)

    ercc = rng.poisson(5000.0 * depth / 1e5).astype(float) + 1.0

    return {
        "hml2_loci": pd.DataFrame(counts, index=HML2_LOCI[:n_loci], columns=samples),
        "control_te": pd.DataFrame(ctrl_counts, index=CONTROL_TE, columns=samples),
        "genes": pd.DataFrame(genes, index=CELL_PROXY_GENES, columns=samples),
        "ercc": pd.Series(ercc, index=samples),
        "aligned_reads": pd.Series(np.round(depth * 30).astype(int), index=samples,
                                   name="aligned_reads"),
        "labels": pd.Series(labels, index=samples, name="case"),
        "is_other": pd.Series(is_other, index=samples, name="is_other"),
        "centers": pd.Series(rng.choice(["PKU", "PUMCH", "SH"], size=n), index=samples,
                             name="center"),
    }
