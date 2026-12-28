#!/usr/bin/env python3
"""Combine independent runs of overlap_direct (or cluster_direct). Errors come from the scatter between runs."""
import json, math, sys
import numpy as np


def profiles(path):
    out = []
    for line in open(path):
        r = json.loads(line)
        y = np.mean(r['bins'], axis=0)
        if y[0] <= 0 or min(y) <= 0:
            raise SystemExit(f"{path}: seed {r['seed']} has a region without support, run longer")
        g = np.log(y) - np.array(r['eta'])
        out.append(g - g[0])
    return np.array(out), r


def main():
    exact = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else None
    p, r = profiles(sys.argv[1])
    n = len(p)
    m = p.mean(0)
    e = p.std(0, ddof=1) / math.sqrt(n) if n > 1 else np.full(len(m), np.nan)
    print(f"{n} runs, beta={r['beta']}, ln F = {m[-1]:.5f} +- {e[-1]:.5f}, run scatter {e[-1]*math.sqrt(n):.4f}, q={r['q']}, phase={r['mean_phase']}, trips={r['trips']}")
    if exact:
        # A region whose ratio is the same in every graph has no scatter, hence the floor for rounding in the output.
        ref = [exact['ln_ratio'][k] for k in r['region_size']]
        z = [(a - b) / max(c, 1e-6) for a, b, c in zip(m[1:], ref[1:], e[1:])]
        print(f"exact {exact['ln_ratio'][-1]:.5f}; deviations in standard errors: last {z[-1]:.2f}, largest {max(map(abs, z)):.2f} of {len(z)}")
        limit = {8: 5.4, 12: 4.5, 16: 4.1}.get(n, 4.5)       # Student t, about 1e-3 two-sided per region
        return int(max(map(abs, z)) > limit)
    return 0


if __name__ == '__main__':
    sys.exit(main())
