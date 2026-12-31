#!/bin/bash
# Exact checks of overlap_direct on eight models and of the checkpoint. SCALE multiplies the run lengths. JOBS programs of two threads run together.
set -euo pipefail
D="$(cd "$(dirname "$0")/.." && pwd)"; SCALE=${SCALE:-1}; JOBS=${JOBS:-4}; W="${WORK:-$(mktemp -d)}"; mkdir -p "$W"
OUT="$W" "$D/build.sh"
python3 "$D/tests/check_divided.py" "$W/divided_test"
lat() { python3 "$D/../tools/make_model.py" --J 1 --out "$W/$1" "${@:2}" >/dev/null; }
lat ring --Lx 2 --Ly 2 --vcut 1; lat square3 --Lx 3 --Ly 3 --vcut 1; lat quad4 --Lx 4 --Ly 4 --vcut 2 --hcut 2; lat chain8 --Lx 8 --Ly 1 --Gamma .5 --vcut 4
cp -R "$D/models/." "$W/"
job() { # model beta sweeps options
  local m=$1 b=$2 n=$(python3 -c "print(int($3*$SCALE))"); shift 3; local tag="$m$(echo "$*" | tr -d ' ')"
  "$W/overlap_direct" "$W/$m/H1.txt" "$W/$m/H2.txt" --beta $b --warm $((n/4)) --sweeps $n --runs 12 --threads 2 --seed ${SEED:-4001} --out "$W/$tag.jsonl" "$@"
  local r=0; python3 "$D/analyze.py" "$W/$tag.jsonl" "$W/$m.json" > "$W/$tag.txt" || r=1
  { echo "== $m $*"; cat "$W/$tag.txt"; [ $r = 0 ] || echo FAILED; } ; return $r
}
export -f job; export D W SCALE
for x in "ring 4" "square3 4" "quad4 8" "chain8 8" "frustrated_fields 4" "xy_chain 4" "strong_exchange 4" "triangle_sign 1.5"; do set -- $x; echo "$1/H1.txt $1/H2.txt $2 $1.json"; done | (cd "$W"; xargs -P $JOBS -L 1 python3 "$D/exact.py")
xargs -P $JOBS -I{} bash -c 'job {}' <<'L'
ring 4 40000
square3 4 10000
frustrated_fields 4 20000
xy_chain 4 40000
chain8 8 10000
strong_exchange 4 1500
triangle_sign 1.5 80000
ring 4 40000 --no-block
frustrated_fields 4 20000 --no-block
quad4 8 3000
ring 4 60000 --cluster
square3 4 30000 --cluster
quad4 8 12000 --cluster
frustrated_fields 4 50000 --cluster
strong_exchange 4 15000 --cluster
chain8 8 30000 --cluster
square3 4 4000 --cluster-and-local
quad4 8 12000 --cluster --pair
quad4 8 12000 --cluster --pair --no-bias
ring 4 40000 --pair --no-bias
quad4 8 12000 --cluster --pieces
L
# A resumed run must continue exactly as the uninterrupted state: two resumptions of one checkpoint agree.
cd "$W"; R="./overlap_direct ring/H1.txt ring/H2.txt --beta 4 --sweeps 500 --seed 77"
$R --warm 300 --checkpoint ck --out a.jsonl; $R --resume ck --out b.jsonl; $R --resume ck --out c.jsonl; cmp b.jsonl c.jsonl
! cmp -s a.jsonl b.jsonl && echo "checkpoint: ok"; echo "all checks passed"
