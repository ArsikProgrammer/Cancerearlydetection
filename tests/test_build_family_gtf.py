"""Тесты сборки GTF негативных контролей (workflow/scripts/build_family_gtf.py)."""
import gzip
import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "build_family_gtf", REPO / "workflow" / "scripts" / "build_family_gtf.py")
build_family_gtf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build_family_gtf)


def rmsk_line(chrom, start, end, strand, repname):
    return (f"1234\t0\t0\t0\t0\t{chrom}\t{start}\t{end}\t(0)\t{strand}\t"
            f"{repname}\tLTR\tERV1\t1\t100\t(0)\t1\n")


RMSK_CONTENT = "".join([
    rmsk_line("chr1", 100, 200, "+", "HERV17-int"),
    rmsk_line("chr1", 300, 400, "-", "LTR17"),
    rmsk_line("chr1", 500, 600, "+", "HERVH-int"),
    rmsk_line("chr1", 700, 800, "+", "HERVH48-int"),
    rmsk_line("chr1", 900, 1000, "+", "LTR7"),
    rmsk_line("chr2", 100, 200, "+", "LTR79"),
    rmsk_line("chr2", 300, 400, "+", "HERVK-int"),
    rmsk_line("chr2", 500, 600, "+", "AluSx"),
])
ERCC_CONTENT = ">ERCC-00002\nACGT\n>ERCC-00003\nACGTACGT\n"


def run_build(tmp_path, rmsk_text, gzipped=False):
    if gzipped:
        rmsk = tmp_path / "rmsk.txt.gz"
        with gzip.open(rmsk, "wt") as fh:
            fh.write(rmsk_text)
    else:
        rmsk = tmp_path / "rmsk.txt"
        rmsk.write_text(rmsk_text, encoding="utf-8")
    ercc = tmp_path / "ERCC92.fa"
    ercc.write_text(ERCC_CONTENT, encoding="utf-8")
    out = tmp_path / "fam.gtf"
    build_family_gtf.build(str(rmsk), str(ercc), str(out))
    fams = {}
    for line in out.read_text(encoding="utf-8").splitlines():
        row = line.split("\t")
        assert row[2] == "exon", f"тип фичи должен быть 'exon', получено {row[2]!r}"
        fam = row[8].split('"')[1]
        fams.setdefault(fam, []).append((row[0], int(row[3]), int(row[4])))
    return fams


def test_family_assignment(tmp_path):
    fams = run_build(tmp_path, RMSK_CONTENT)
    assert len(fams["HERV-W"]) == 2
    assert len(fams["HERV-H"]) == 3
    assert len(fams["Alu"]) == 1
    assert sorted(fams) == ["Alu", "ERCC-00002", "ERCC-00003", "HERV-H", "HERV-W"]
    assert ("chr1", 101, 200) in fams["HERV-W"]
    assert ("ERCC-00002", 1, 4) in fams["ERCC-00002"]
    assert ("ERCC-00003", 1, 8) in fams["ERCC-00003"]


def test_family_assignment_gzip(tmp_path):
    fams = run_build(tmp_path, RMSK_CONTENT, gzipped=True)
    assert len(fams["HERV-W"]) == 2
    assert len(fams["HERV-H"]) == 3
