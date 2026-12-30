#!/bin/bash
# run.sh L beta cut warm n seed K home : one run with the given biases, started near region number home
D="$(cd "$(dirname "$0")" && pwd)"; mkdir -p "$D/out"; f="$D/out/X_$1x$1_$2_$3_$6_K$7"
HOME_K=$8 "$D/overlap_symmetric" $1 $1 $2 $3 $4 $5 $6 $7 "$D/weights/e_$1_$2_$3_$7.eta" > "$f.tmp" 2> "$f.err" && mv "$f.tmp" "$f.txt"
