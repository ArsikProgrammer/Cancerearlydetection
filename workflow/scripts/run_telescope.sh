#!/usr/bin/env bash
# run_telescope.sh <bam> <hml2_loci.gtf> <out.tsv>
# Telescope: EM-распределение мультимаппящихся ридов по локусам HML-2.
# BAM должен быть collated (выравнивания пар идут подряд) — coordinate-sorted не работает.
# Каждый запуск идёт в собственном рабочем каталоге: Telescope пишет выдачу
# в текущий каталог с фиксированным именем, и параллельные задания затёрли бы её.
set -euo pipefail
BAM="$(realpath "$1")"; ANNO="$(realpath "$2")"; OUT="$3"
case "$OUT" in /*) ;; *) OUT="$PWD/$OUT";; esac
COLL="${BAM%.bam}.collated.tmp.bam"
WORK="$(dirname "$OUT")/.telescope_work_$$"
mkdir -p "$WORK"
cleanup() { rm -rf "$WORK" "$COLL"; }
trap cleanup EXIT
samtools collate -@ 2 -o "$COLL" "$BAM"
( cd "$WORK" && telescope assign --exp_tag=hml2 "$COLL" "$ANNO" )
# имена выдачи различаются между версиями Telescope
for f in "$WORK"/hml2-telescope_report.tsv "$WORK"/telescope-hml2_report.tsv "$WORK"/telescope_results.hml2.tsv "$WORK"/telescope-TE_counts.tsv; do
  if [ -f "$f" ]; then mv "$f" "$OUT"; break; fi
done
if [ ! -s "$OUT" ]; then
  echo "telescope: выходной файл не найден (проверьте версию Telescope)" >&2
  exit 1
fi
