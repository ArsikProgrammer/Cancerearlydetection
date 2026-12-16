"""Слияние по-образцовых выдач featureCounts в одну матрицу.

Запуск: python merge_counts.py <out.tsv> <in1.tsv> <in2.tsv> ...
Колонка счётчиков каждой выдачи называется путём к BAM — это сохраняется
в объединённой матрице (ядро анализа само приводит пути к именам образцов).
"""
import sys

import pandas as pd


def main():
    out, *inputs = sys.argv[1:]
    merged = None
    for path in inputs:
        df = pd.read_csv(path, sep="\t", comment="#")
        cols = [c for c in df.columns
                if c not in ("Chr", "Start", "End", "Strand", "Length")]
        df = df[cols].set_index("Geneid")
        merged = df if merged is None else merged.join(df, how="outer")
    merged.fillna(0).astype(int).reset_index().to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main()
