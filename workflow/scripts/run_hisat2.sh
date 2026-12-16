#!/usr/bin/env bash
# run_hisat2.sh <r1> <r2> <out.bam> <threads> <out_depth.tsv>
# Выравнивание HISAT2 с сохранением мультимаппирующихся ридов (-k 50) для Telescope.
# Работа разбита на 4 куска с чекпоинтами: после сбоя перезапуск продолжает
# с незавершённого куска, а не начинает сначала (важно для нестабильной WSL).
set -euo pipefail
R1="$1"; R2="$2"; OUT="$3"; THREADS="${4:-8}"; DEPTH="${5:-${OUT%.bam}.depth.tsv}"
IDX="data/ref/hisat2_index/herv"
N=4
WORK="${OUT%.bam}.work"
mkdir -p "$(dirname "$OUT")" "$(dirname "$DEPTH")" "$WORK"
# убрать куски сортировки от старого формата прерванных попыток
rm -f "${OUT}.tmp."*.bam

# части ридов: запись i попадает в часть i%N; пары синхронны -> пара не рвётся.
# Чекпоинт: готовая часть не пересчитывается.
split_mate() { # <in.fq> <prefix>
  local in="$1" pref="$2" p done_all=1
  for p in $(seq 0 $((N - 1))); do
    [ -f "$WORK/$pref.part$p" ] || { done_all=0; break; }
  done
  [ "$done_all" = "1" ] && return 0
  awk -v n="$N" -v pref="$WORK/$pref" \
      '{ r = int((NR - 1) / 4) % n; print > (pref ".part" r ".tmp") }' "$in"
  for p in $(seq 0 $((N - 1))); do
    mv -f "$WORK/$pref.part$p.tmp" "$WORK/$pref.part$p"
  done
}
split_mate "$R1" r1
split_mate "$R2" r2

for p in $(seq 0 $((N - 1))); do
  CB="$WORK/chunk$p.bam"
  [ -f "$CB" ] && continue
  hisat2 -p "$THREADS" -x "$IDX" -1 "$WORK/r1.part$p" -2 "$WORK/r2.part$p" \
    -k 50 --no-unal 2>> "${OUT%.bam}.hisat2.log" \
    | samtools sort -@ 2 -m 250M -T "$WORK/sort_p$p" -o "$CB.tmp" -
  mv -f "$CB.tmp" "$CB"
done

samtools merge -@ 2 -f "$OUT.tmp.bam" "$WORK"/chunk*.bam
mv -f "$OUT.tmp.bam" "$OUT"
samtools index "$OUT"

# NH:i:1 -> уникальный рид; NH:i:>1 -> мультимаппирующийся; считаем первичные
# выравнивания (без secondary/supplementary/unmapped), один рид = одна запись.
STATS=$(samtools view -F 2308 "$OUT" | awk '{
  nh = 0
  for (i = 12; i <= NF; i++) if ($i ~ /^NH:i:/) { split($i, a, ":"); nh = a[3] + 0; break }
  if (nh == 1) u++; else if (nh > 1) m++
} END { print u + 0, m + 0 }')
UNIQ="${STATS% *}"
MULTI="${STATS#* }"
printf 'metric\tvalue\nuniquely_mapped\t%s\nmulti_mapped\t%s\ntotal_mapped\t%s\n' \
  "$UNIQ" "$MULTI" "$((UNIQ + MULTI))" > "$DEPTH"

rm -rf "$WORK"
