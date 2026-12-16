import gzip

import pandas as pd

import src.preflight as preflight


def _write_ref(ref):
    ref.mkdir(parents=True, exist_ok=True)
    (ref / "ERCC92.fa").write_text(
        "".join(f">ERCC-{i:06d}\nACGT\n" for i in range(1, 93)))
    (ref / "genome.fa").write_text(
        ">chr1\nACGTACGT\n" + "".join(f">ERCC-{i:06d}\nACGT\n" for i in range(1, 93)))
    (ref / "hml2_loci.gtf").write_text(
        'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "x";\n' * 25)
    (ref / "te_family_annotation.gtf").write_text(
        'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "ERCC-000001";\n'
        'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "HERV-W";\n'
        'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "HERV-H";\n'
        'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "Alu";\n')
    (ref / "gencode.v27.annotation.gtf").write_text(
        'chr1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "g";\n')


def _write_raw(raw, sample_ids):
    raw.mkdir(parents=True, exist_ok=True)
    for s in sample_ids:
        for mate in (1, 2):
            with gzip.open(raw / f"{s}_{mate}.fastq.gz", "wt") as fh:
                fh.write("@read1\nACGTACGTACGTACGTACGTACGTACGTAC\n"
                         "+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n")


def _write_config(config, sample_ids):
    config.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "sample_id": sample_ids, "srr": sample_ids,
        "cohort": ["lung_cancer", "healthy"],
    }).to_csv(config / "samples.tsv", sep="\t", index=False)


def _setup(tmp_path, monkeypatch):
    ref, raw, config = tmp_path / "ref", tmp_path / "raw", tmp_path / "config"
    monkeypatch.setattr(preflight, "REF", ref)
    monkeypatch.setattr(preflight, "RAW", raw)
    monkeypatch.setattr(preflight, "CONFIG", config / "samples.tsv")
    return ref, raw, config


def test_check_ref_and_raw_ok(tmp_path, monkeypatch):
    ref, raw, config = _setup(tmp_path, monkeypatch)
    _write_ref(ref)
    _write_raw(raw, ["S1", "S2"])
    _write_config(config, ["S1", "S2"])
    problems = []
    preflight.check_ref(problems)
    preflight.check_raw(problems)
    assert problems == []


def test_check_ref_flags_ercc_count(tmp_path, monkeypatch):
    ref, _, _ = _setup(tmp_path, monkeypatch)
    _write_ref(ref)
    (ref / "ERCC92.fa").write_text(">ERCC-000001\nACGT\n")
    problems = []
    preflight.check_ref(problems)
    assert any("ERCC92.fa" in p for p in problems)


def test_check_ref_flags_wrong_feature_type(tmp_path, monkeypatch):
    ref, _, _ = _setup(tmp_path, monkeypatch)
    _write_ref(ref)
    bad = (ref / "te_family_annotation.gtf").read_text(encoding="utf-8")
    (ref / "te_family_annotation.gtf").write_text(
        bad.replace("\texon\t", "\texton\t"), encoding="utf-8")
    problems = []
    preflight.check_ref(problems)
    assert any("не 'exon'" in p for p in problems)


def test_check_raw_flags_corrupt_gzip(tmp_path, monkeypatch):
    _, raw, config = _setup(tmp_path, monkeypatch)
    _write_raw(raw, ["S1", "S2"])
    _write_config(config, ["S1", "S2"])
    (raw / "S1_1.fastq.gz").write_bytes(b"\x1f\x8b" + b"\x00" * 64)
    problems = []
    preflight.check_raw(problems)
    assert any("S1_1.fastq.gz" in p for p in problems)


def test_check_raw_flags_missing_cohort(tmp_path, monkeypatch):
    _, raw, config = _setup(tmp_path, monkeypatch)
    _write_raw(raw, ["S1", "S2"])
    _write_config(config, ["S1", "S2"])
    pd.DataFrame({"sample_id": ["S1", "S2"], "srr": ["S1", "S2"],
                  "cohort": ["lung_cancer", "lung_cancer"]}).to_csv(
        config / "samples.tsv", sep="\t", index=False)
    problems = []
    preflight.check_raw(problems)
    assert any("healthy" in p for p in problems)
