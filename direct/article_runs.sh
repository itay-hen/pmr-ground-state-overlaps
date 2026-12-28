#!/bin/bash
# Rerun the calculations of the first table and the region profiles of the article into a new directory: article_runs.sh OUTDIR [MODEL-BETA-TAG]. Seeds are 70001+103r, r=0..11, unless an entry sets its own.
# The two q24 jobs need more than 64 spins and use a second build.
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; O=$1; ONLY=${2:-}; mkdir -p "$O"; O="$(cd "$O" && pwd)"
OUT="$O/bin" "$D/build.sh"; OUT="$O/bin576" "$D/build.sh" -DNMAX=576
while read -r m b n th tag opt; do
  [ -z "$ONLY" ] || [ "$ONLY" = "$m-$b-$tag" ] || continue
  X=bin; [ $m = q24 ] && X=bin576
  /usr/bin/time -p "$O/$X/overlap_direct" "$D/models/$m/H1.txt" "$D/models/$m/H2.txt" --beta $b --warm $((n/4)) --sweeps $n --runs 12 --threads $th --seed 70001 $opt --out "$O/$m-$b-$tag.jsonl" 2> "$O/$m-$b-$tag.time" < /dev/null
done < "$D/article_runs.txt"
