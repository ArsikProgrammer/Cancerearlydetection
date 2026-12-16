"""Разбор выдач Telescope, featureCounts и файлов глубины в матрицы счётчиков."""
import pandas as pd

# имена колонок со счётчиками в разных версиях Telescope
TELESCOPE_COUNT_COLUMNS = ("final_count", "final_aln", "final_aligned", "count")


def read_telescope_counts(path: str, column: str = None) -> pd.Series:
    """Один образец: TSV выдачи Telescope (telescope-{tag}_report.tsv
    или telescope_results.{tag}.tsv в зависимости от версии).

    column= задаёт колонку со счётчиками явно; по умолчанию берётся
    первая найденная из TELESCOPE_COUNT_COLUMNS (в актуальных версиях — final_count).
    Строки-сентинелы Telescope (начинаются с '__', например __no_feature)
    отбрасываются — это невостребованные риды, а не локусы.
    """
    df = pd.read_csv(path, sep="\t", comment="#")
    if "transcript" not in df.columns:
        raise ValueError("ожидается колонка 'transcript'")
    if column is None:
        for c in TELESCOPE_COUNT_COLUMNS:
            if c in df.columns:
                column = c
                break
    if column is None or column not in df.columns:
        raise ValueError(f"нет колонки со счётчиками (ожидалась одна из "
                         f"{TELESCOPE_COUNT_COLUMNS}), найдено: {list(df.columns)}")
    df = df[~df["transcript"].astype(str).str.startswith("__")]
    return df.set_index("transcript")[column]


def read_featurecounts(path: str) -> pd.DataFrame:
    """Матрица featureCounts: колонка Geneid + одна или несколько count-колонок."""
    df = pd.read_csv(path, sep="\t", comment="#")
    if "Geneid" not in df.columns:
        raise ValueError("ожидается колонка Geneid")
    count_cols = [c for c in df.columns if c not in ("Geneid", "Chr", "Start", "End",
                                                     "Strand", "Length")]
    return df.set_index("Geneid")[count_cols]


def read_depth_file(path: str) -> dict:
    """Файл глубины образца (workflow/scripts/run_hisat2.sh): TSV metric<таб>value
    с ключами uniquely_mapped, multi_mapped, total_mapped."""
    df = pd.read_csv(path, sep="\t")
    return {str(k): float(v) for k, v in zip(df["metric"], df["value"])}
