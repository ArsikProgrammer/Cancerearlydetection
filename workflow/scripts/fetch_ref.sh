#!/usr/bin/env bash
# fetch_ref.sh — скачивание референсов в data/ref/ (запускать из корня репо).
# Источники:
#   - hg38: UCSC (https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/)
#   - GENCODE v27: EBI FTP (как в статье GSE174302)
#   - ERCC92: Thermo Fisher (ERCC92.zip); при отказе — зеркало GitHub
#   - локусы HERV-K HML-2: Subramanian et al. 2011 (табл. 1+2), hg38,
#     telescope_annotation_db (Git LFS)
#   - RepeatMasker (UCSC): семейства HERV-W/HERV-H/Alu как негативные контроли
set -euo pipefail
mkdir -p data/ref
cd data/ref

echo "== геном hg38 (UCSC) =="
if [ ! -s hg38.fa ]; then
  curl -fL -o hg38.fa.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
  gunzip hg38.fa.gz
fi

echo "== GENCODE v27 (EBI) =="
if [ ! -s gencode.v27.annotation.gtf ]; then
  curl -fL -o gencode.v27.annotation.gtf.gz \
    https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/gencode.v27.annotation.gtf.gz
  gunzip gencode.v27.annotation.gtf.gz
fi

echo "== ERCC (Thermo Fisher / зеркало) =="
if [ ! -s ERCC92.fa ]; then
  rm -f ERCC92.fa
  curl -fL -o ERCC92.zip https://tools.thermofisher.com/content/sfs/manuals/ERCC92.zip \
    && unzip -o ERCC92.zip \
    || curl -fL -o ERCC92.fa \
       https://raw.githubusercontent.com/mschertzer/ercc_analysis/master/ERCC92.fa
fi
N_ERCC=$(grep -c '^>' ERCC92.fa || true)
if [ "$N_ERCC" -ne 92 ]; then
  echo "ERCC92.fa повреждён ($N_ERCC записей вместо 92) — удалите его и перезапустите" >&2
  exit 1
fi

echo "== локусы HERV-K HML-2 (telescope_annotation_db, Git LFS) =="
if [ ! -s hml2_loci.gtf ]; then
  curl -fL -o subramanianT1.gtf \
    https://media.githubusercontent.com/media/mlbendall/telescope_annotation_db/master/refs/hg38.subramanianT1.gtf
  curl -fL -o subramanianT2.gtf \
    https://media.githubusercontent.com/media/mlbendall/telescope_annotation_db/master/refs/hg38.subramanianT2.gtf
  cat subramanianT1.gtf subramanianT2.gtf > hml2_loci.gtf
fi

echo "== RepeatMasker (UCSC) =="
if [ ! -s rmsk.txt.gz ]; then
  curl -fL -o rmsk.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
fi

echo "== геном hg38 + ERCC-контиги =="
if [ ! -s genome.fa ] || [ genome.fa -ot hg38.fa ] || [ genome.fa -ot ERCC92.fa ]; then
  cat hg38.fa ERCC92.fa > genome.fa
fi

echo "== GTF семейств TE + ERCC =="
if [ ! -s te_family_annotation.gtf ] || [ te_family_annotation.gtf -ot rmsk.txt.gz ] \
   || [ te_family_annotation.gtf -ot ERCC92.fa ]; then
  python ../../workflow/scripts/build_family_gtf.py rmsk.txt.gz ERCC92.fa te_family_annotation.gtf
fi

echo "готово: data/ref/{genome.fa, ERCC92.fa, gencode.v27.annotation.gtf, hml2_loci.gtf, te_family_annotation.gtf}"
