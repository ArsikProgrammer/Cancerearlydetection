"""Проверка готовности данных и референсов перед запуском конвейера.

Запуск из корня репо: python -m src.preflight
FASTQ-файлы проверяются полностью (полное чтение gzip — ловит битые
докачки, которые не видно по началу файла).

Печатает найденные проблемы по-русски; код возврата 1, если проблемы есть.
"""
import gzip
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
REF = REPO / "data" / "ref"
RAW = REPO / "data" / "raw"
CONFIG = REPO / "config" / "samples.tsv"

GZIP_MAGIC = b"\x1f\x8b"


def _ercc_records(path: Path) -> int:
    with path.open(encoding="utf-8") as fh:
        return sum(1 for line in fh if line.startswith(">"))


def check_ref(problems):
    ercc = REF / "ERCC92.fa"
    if not ercc.exists() or ercc.stat().st_size == 0:
        problems.append("data/ref/ERCC92.fa отсутствует или пуст "
                        "(нужны 92 записи ERCC-спайк-инов)")
    elif _ercc_records(ercc) != 92:
        problems.append(f"data/ref/ERCC92.fa: найдено {_ercc_records(ercc)} записей, "
                        "ожидается 92")

    genome = REF / "genome.fa"
    if not genome.exists() or genome.stat().st_size == 0:
        problems.append("data/ref/genome.fa отсутствует или пуст")
    else:
        tail = b""
        with genome.open("rb") as fh:
            fh.seek(max(0, genome.stat().st_size - 200_000))
            tail = fh.read()
        if b">ERCC-" not in tail:
            problems.append("data/ref/genome.fa не содержит ERCC-контигов "
                            "(пересобрать: cat hg38.fa ERCC92.fa > genome.fa)")

    hml2 = REF / "hml2_loci.gtf"
    if not hml2.exists() or hml2.stat().st_size == 0:
        problems.append("data/ref/hml2_loci.gtf отсутствует или пуст")
    else:
        n = sum(1 for _ in hml2.open(encoding="utf-8"))
        if n < 20:
            problems.append(f"data/ref/hml2_loci.gtf: всего {n} записей — "
                            "файл повреждён (ожидается ~89 локусов HML-2)")

    fam = REF / "te_family_annotation.gtf"
    if not fam.exists() or fam.stat().st_size == 0:
        problems.append("data/ref/te_family_annotation.gtf отсутствует или пуст")
    else:
        wanted = [('gene_id "ERCC-', "ERCC"), ('gene_id "HERV-W"', "HERV-W"),
                  ('gene_id "HERV-H"', "HERV-H"), ('gene_id "Alu"', "Alu")]
        found = set()
        bad_feature = 0
        with fam.open(encoding="utf-8") as fh:
            for line in fh:
                for pat, _ in wanted:
                    if pat in line:
                        found.add(pat)
                f = line.split("\t", 3)
                if len(f) < 4 or f[2] != "exon":
                    bad_feature += 1
        for pat, name in wanted:
            if pat not in found:
                problems.append(f"data/ref/te_family_annotation.gtf: нет записей {name} "
                                "(пересобрать build_family_gtf.py)")
        if bad_feature:
            problems.append(f"data/ref/te_family_annotation.gtf: строк с типом фичи "
                            f"не 'exon' — {bad_feature} (featureCounts их не увидит; "
                            "пересобрать build_family_gtf.py)")

    gtf = REF / "gencode.v27.annotation.gtf"
    if not gtf.exists() or gtf.stat().st_size == 0:
        problems.append("data/ref/gencode.v27.annotation.gtf отсутствует или пуст")


def _fastq_ok(path: Path):
    if not path.exists():
        return "файл отсутствует"
    if path.stat().st_size == 0:
        return "файл пуст (0 байт)"
    with path.open("rb") as fh:
        if fh.read(2) != GZIP_MAGIC:
            return "не gzip (битая докачка?)"
        fh.seek(0)
        try:
            with gzip.open(fh) as gz:
                head = [gz.readline().decode("utf-8", "replace") for _ in range(4)]
                if not head[0].startswith("@") or not head[2].startswith("+"):
                    return "не похоже на FASTQ (первые строки не @.../+...)"
                if len(head[1].strip()) != len(head[3].strip()):
                    return "длина прочтения и качества не совпадают"
                while gz.read(1 << 20):
                    pass
        except (OSError, EOFError) as e:
            return f"gzip повреждён ({e})"
    return None


def check_raw(problems):
    if not CONFIG.exists():
        problems.append("config/samples.tsv отсутствует")
        return
    samples = pd.read_csv(CONFIG, sep="\t")
    for col in ("sample_id", "srr", "cohort"):
        if col not in samples.columns:
            problems.append(f"config/samples.tsv: нет колонки {col}")
            return
    if samples["sample_id"].duplicated().any():
        problems.append("config/samples.tsv: sample_id повторяются")
    for _, row in samples.iterrows():
        for mate in (1, 2):
            path = RAW / f"{row['sample_id']}_{mate}.fastq.gz"
            err = _fastq_ok(path)
            if err:
                problems.append(f"data/raw/{path.name}: {err}")
    for cohort in ("lung_cancer", "healthy"):
        if cohort not in set(samples["cohort"]):
            problems.append(f"config/samples.tsv: нет ни одного образца когорты {cohort}")


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    problems = []
    check_ref(problems)
    check_raw(problems)
    if problems:
        print(f"preflight: найдено проблем — {len(problems)}:")
        for p in problems:
            print(f"  - {p}")
        sys.exit(1)
    print("preflight: данные и референсы в порядке (gzip проверен полностью)")


if __name__ == "__main__":
    main()
