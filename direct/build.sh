#!/bin/bash
# Build overlap_direct. Extra flags are passed on, e.g. -DNMAX=128 for more than 64 spins.
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"; O="${OUT:-$D/build}"; mkdir -p "$O"
CXX=${CXX:-c++}; NATIVE=-march=native; [ "$(uname -m)" = arm64 ] && NATIVE=-mcpu=native
"$CXX" -O3 $NATIVE -ffast-math -fno-finite-math-only -std=c++20 -Wall -pthread "$@" -o "$O/overlap_direct" "$D/overlap_direct.cpp"
"$CXX" -O3 $NATIVE -ffast-math -fno-finite-math-only -std=c++20 -Wall -o "$O/divided_test" "$D/tests/divided_test.cpp"
