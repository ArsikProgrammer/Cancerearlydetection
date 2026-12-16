#!/usr/bin/env bash
# По-образцовый прогон пилота: каждый образец целиком отдельным запуском.
# Устойчивее к сбоям: падение теряет только текущий шаг одного образца.
set -euo pipefail
cd "$(dirname "$0")/../.."
exec > /root/pilot.log 2>&1

source /root/miniconda3/etc/profile.d/conda.sh
conda activate herv-luad

SAMPLES=$(tail -n +2 config/samples.tsv | cut -f1)
for s in $SAMPLES; do
  echo "=== образец $s ($(date +%H:%M)) ==="
  snakemake --unlock > /dev/null 2>&1 || true
  snakemake -j8 --resources mem_mb=9000 --rerun-incomplete \
    "results/counts/telescope/$s.tsv" \
    "results/counts/family_counts/$s.tsv" \
    "results/counts/gene_counts/$s.tsv"
done

echo "=== анализ и отчёт ($(date +%H:%M)) ==="
snakemake --unlock > /dev/null 2>&1 || true
snakemake -j8 --rerun-incomplete results/report.md
echo "PILOT_DONE"
