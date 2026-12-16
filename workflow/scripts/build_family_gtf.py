#!/usr/bin/env python
"""Сборка GTF негативных контролей (HERV-W, HERV-H, Alu) и ERCC из UCSC rmsk + ERCC92.fa.

Запуск: python build_family_gtf.py <rmsk.txt[.gz]> <ERCC92.fa> <out.gtf>
Каждая запись — один интервал RepeatMasker с gene_id = семейство; featureCounts
суммирует их в один счётчик на семейство. ERCC — по контигам из ERCC92.fa.
"""
import gzip
import sys

# В UCSC rmsk семейства HERV размечены именами RepBase:
# HERV-W = HERV17 (интегральная часть HERV17-int и LTR17),
# HERV-H = HERVH/HERVH48 (HERVH*-int) и LTR7/LTR7A/B/C/Y.
# Имена вида LTR70..LTR79 — другие семейства, в контроль не входят.
FAMILY_RULES = [
    ("HERV-W", lambda n: n.startswith("HERV17") or n == "LTR17"),
    ("HERV-H", lambda n: n.startswith("HERVH")
     or n in {"LTR7", "LTR7A", "LTR7B", "LTR7C", "LTR7Y"}),
    ("Alu", lambda n: "Alu" in n),
]


def write_interval(out, chrom, start, end, strand, gene_id):
    cols = [chrom, "build_family", "exon", str(start), str(end), ".",
            strand, ".", f'gene_id "{gene_id}";']
    out.write("\t".join(cols) + "\n")


def build(rmsk_path, ercc_path, out_path):
    with open(out_path, "w") as out:
        with open(rmsk_path, "rb") as probe:
            gzipped = probe.read(2) == b"\x1f\x8b"
        opener = gzip.open if gzipped else open
        with opener(rmsk_path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 13:
                    continue
                # rmsk: genoName=5 genoStart=6 genoEnd=7 strand=9 repName=10
                chrom = f[5]
                start, end = int(f[6]), int(f[7])
                strand, repname = f[9], f[10]
                for fam, matches in FAMILY_RULES:
                    if matches(repname):
                        write_interval(out, chrom, start + 1, end, strand, fam)
                        break
        name, length = None, 0
        with open(ercc_path) as fa:
            for line in fa:
                if line.startswith(">"):
                    if name is not None:
                        write_interval(out, name, 1, length, "+", name)
                    name = line[1:].split()[0]
                    length = 0
                else:
                    length += len(line.strip())
        if name is not None:
            write_interval(out, name, 1, length, "+", name)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit("usage: build_family_gtf.py <rmsk.txt[.gz]> <ERCC92.fa> <out.gtf>")
    build(sys.argv[1], sys.argv[2], sys.argv[3])
