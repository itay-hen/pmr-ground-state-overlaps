#!/usr/bin/env python3
"""Compare divided.hpp with the series sum_m t^(q+m)/(q+m)! h_m(x-min x) in exact integer arithmetic."""
import math, random, subprocess, sys
from fractions import Fraction


def reference(x, t):
    lo = min(x); y = [int((Fraction(v) - Fraction(lo)) * 2**60) for v in x]; tt = Fraction(t); w = (max(x) - lo) * t; q = len(x) - 1
    M = int(1.3 * w + 14 * math.sqrt(w) + 90); S = 420 + 12 * M; h = [1 << S]   # S: fixed-point bits, enough for 1/M!
    h = [1 << S] + [0] * M
    for v in y:
        if v:
            a = 0
            for m in range(M + 1): a = h[m] + (v * a >> 60); h[m] = a
    r, s = 1 << S, 0
    for m in range(M + 1): s += h[m] * r >> S; r = r * tt.numerator // (tt.denominator * (m + q + 1))
    e = s.bit_length() - 200
    return math.log(s >> e if e > 0 else s) + (max(e, 0) - S) * math.log(2) + q * math.log(t) - math.lgamma(q + 1) + t * lo


random.seed(3); cases = []
for n in (1, 2, 3, 6, 20, 60, 150):
    for t in (.0625, 1, 4, 8):
        for k, w in enumerate((2, 40, 90)):
            if n * t <= 480: cases.append((t, [random.uniform(-w / 2, w / 2) if k != 1 else 2. * random.randrange(-10, 11) for _ in range(n)]))
out = subprocess.run([sys.argv[1]], input=''.join(' '.join(map(repr, [t] + x)) + '\n' for t, x in cases), capture_output=True, text=True, check=True).stdout.split()
worst = max(abs(float(o) - reference(x, t)) for o, (t, x) in zip(out, cases))
print(f'divided differences: {len(cases)} cases, up to 150 nodes, largest error of the logarithm {worst:.1e}')
sys.exit(len(out) != len(cases) or worst > 1e-9)
