#!/bin/bash
# Rerun the calculations for the transverse-field Ising model of the article into a new directory: ising_runs.sh OUTDIR [L-G1-BETA].
# Each line of ising_runs.txt gives L, the fields of H1 and H2, the projection length, the discarded and retained sweeps and the first seed; the twelve runs have seeds SEED+103r, r=0..11.
# The input files are written by make_ising.py. Lattices with more than 64 spins use a second build.
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; O=$1; ONLY=${2:-}; mkdir -p "$O"; O="$(cd "$O" && pwd)"
OUT="$O/bin" "$D/build.sh"; OUT="$O/bin576" "$D/build.sh" -DNMAX=576
while read -r L g1 g2 b w n s; do
  [ -z "$ONLY" ] || [ "$ONLY" = "$L-$g1-$b" ] || continue
  m="$O/models/L$L-$g1-$g2"; python3 "$D/make_ising.py" $L $g1 $g2 "$m"
  X=bin576; [ $L -le 8 ] && X=bin
  /usr/bin/time -p "$O/$X/overlap_direct" "$m/H1.txt" "$m/H2.txt" --beta $b --warm $w --sweeps $n --runs 12 --threads 4 --seed $s --pair --no-bias --cluster --out "$O/L$L-$g1-$g2-b$b.jsonl" 2> "$O/L$L-$g1-$g2-b$b.time" < /dev/null
done < "$D/ising_runs.txt"
