"""Нормировка матриц счётчиков: RPM и масштабирование по ERCC-спайк-инам."""
import numpy as np
import pandas as pd


def rpm(counts: pd.DataFrame, depth: pd.Series = None) -> pd.DataFrame:
    """Reads per million. counts: признаки x образцы (столбцы — образцы).

    depth — глубина библиотеки (число выравненных ридов) по образцам.
    По умолчанию берётся сумма по матрице — это допустимо только для матриц,
    покрывающих всю библиотеку; для подмножеств признаков глубина обязательна.
    """
    if depth is None:
        depth = counts.sum(axis=0)
    else:
        depth = depth.reindex(counts.columns)
        if depth.isna().any():
            raise ValueError("глубина задана не для всех образцов")
    if (depth <= 0).any():
        raise ValueError("образец с нулевой глубиной выравнивания")
    return counts.div(depth, axis=1) * 1e6


def ercc_scale_factors(ercc_counts: pd.Series, depth: pd.Series = None) -> pd.Series:
    """Масштабные коэффициенты: референсный уровень ERCC / наблюдаемый.

    ercc_counts: суммарные счётчики ERCC по образцам (Series: образец -> счётчики).
    depth: глубина библиотеки по образцам. Если задана, референс считается по
    удельному содержанию ERCC (счётчики / глубина) — иначе поправка на ERCC
    дублирует нормировку RPM по глубине.
    Возвращает Series (образец -> множитель > 1 для библиотек с недобором сигнала).
    """
    if (ercc_counts <= 0).any():
        raise ValueError("ERCC-счётчики должны быть положительными")
    if depth is None:
        ref = ercc_counts.median()
        return ref / ercc_counts
    unit = ercc_counts / depth.reindex(ercc_counts.index)
    return unit.median() / unit


def apply_scale(df: pd.DataFrame, scale: pd.Series) -> pd.DataFrame:
    """Умножить столбцы df на масштабные коэффициенты (по имени образца)."""
    return df.mul(scale.reindex(df.columns), axis=1)


def log_transform(df: pd.DataFrame) -> pd.DataFrame:
    return np.log1p(df)
