#!/usr/bin/env python3
"""Exact ln(Z_R/Z_empty) for the nested regions of overlap_direct, by applying exp(-beta H/2) to |+>. Up to about 16 spins.
Usage: exact.py H1.txt H2.txt beta out.json"""
import json, sys
import numpy as np


def terms(path):
    out = []
    for line in open(path):
        w = line.split('#')[0].split()
        if w:
            out.append((float(w[0]), [(int(a) - 1, b.upper()) for a, b in zip(w[1::2], w[2::2])]))
    return out


def operator(ts, n):
    idx = np.arange(1 << n)
    diag, off = np.zeros(1 << n), {}
    for c, p in ts:
        x = z = 0; f = complex(c)
        for i, o in p:
            if o in 'XY': x |= 1 << i
            if o in 'ZY': z |= 1 << i
            if o == 'Y': f *= 1j
        v = idx & z
        par = np.zeros(1 << n, dtype=int)
        for i in range(n): par ^= (v >> i) & 1
        s = f * (1 - 2 * par)                       # acts on the state before the flip
        if x: off[x] = off.get(x, 0) + s
        else: diag = diag + s.real
    def apply(v):
        r = diag * v
        for x, a in off.items(): r = r + (a * v)[idx ^ x]
        return r
    return apply, float(np.abs(diag).max() + sum(np.abs(a).max() for a in off.values()))


def evolve(ts, n, t):
    H, norm = operator(ts, n)
    v = np.ones(1 << n, dtype=complex)
    steps = max(1, int(np.ceil(norm * t / 4)))
    for _ in range(steps):
        w, term, k = v.copy(), v.copy(), 0
        while True:
            k += 1; term = -H(term) * (t / steps) / k; w = w + term
            if np.abs(term).max() < 1e-17 * np.abs(w).max(): break
        v = w / np.linalg.norm(w)
    return v


def main():
    f1, f2, beta, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    t1, t2 = terms(f1), terms(f2)
    n = max(i for _, p in t1 + t2 for i, _ in p) + 1
    a, b = evolve(t1, n, beta / 2), evolve(t2, n, beta / 2)
    root = list(range(n))
    def find(i):
        while root[i] != i: i = root[i]
        return i
    for _, p in t2:
        for i, _ in p[1:]: root[find(i)] = find(p[0][0])
    lab = {}
    part = [lab.setdefault(find(i), len(lab)) for i in range(n)]
    order = sorted(range(n), key=lambda i: part[i])
    A, B = (v.reshape((2,) * n).transpose([n - 1 - i for i in order]) for v in (a, b))
    res = []
    for k in range(n + 1):                          # Tr(rho_R^A rho_R^B) for R = the first k sites
        x, y = A.reshape(1 << k, -1), B.reshape(1 << k, -1)
        if k <= n // 2:
            res.append(np.trace((x @ x.conj().T) @ (y @ y.conj().T)).real)
        else:
            res.append((np.abs(x.conj().T @ y) ** 2).sum())
    json.dump({'beta': beta, 'ln_ratio': [float(np.log(v / res[0])) for v in res]}, open(out, 'w'))
    print(out, np.log(res[-1] / res[0]))


if __name__ == '__main__':
    main()
