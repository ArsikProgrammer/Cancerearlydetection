#!/usr/bin/env bash
# fetch_fastq.sh <SRR> <out_1.fastq.gz> <out_2.fastq.gz>
# Прямое скачивание готовых FASTQ с ENA (EBI) с докачкой при обрыве.
# Разкладка ENA: vol1/fastq/<SRR[:6]>/<SRR[-3:]>/<SRR>/<SRR>_{1,2}.fastq.gz
set -euo pipefail
SRR="$1"; OUT1="$2"; OUT2="$3"
BASE="https://ftp.sra.ebi.ac.uk/vol1/fastq/${SRR:0:6}/${SRR: -3}/${SRR}"
mkdir -p "$(dirname "$OUT1")"
curl -fL -C - --retry 100 --retry-all-errors --retry-delay 5 \
  --speed-limit 5000 --speed-time 30 -o "$OUT1" "${BASE}/${SRR}_1.fastq.gz"
curl -fL -C - --retry 100 --retry-all-errors --retry-delay 5 \
  --speed-limit 5000 --speed-time 30 -o "$OUT2" "${BASE}/${SRR}_2.fastq.gz"
