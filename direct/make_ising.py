"""Write the two input files of the transverse-field Ising pair on a periodic L x L square lattice:
make_ising.py L G1 G2 DIR writes DIR/H1.txt and DIR/H2.txt for H = -sum_<ij> Z_i Z_j - g sum_i X_i at g = G1 and g = G2."""
import os
import sys

L = int(sys.argv[1]); g1 = float(sys.argv[2]); g2 = float(sys.argv[3]); d = sys.argv[4]; os.makedirs(d, exist_ok=True)
bonds = []
for y in range(L):
    for x in range(L):
        s = y * L + x + 1; bonds += [(s, y * L + (x + 1) % L + 1), (s, ((y + 1) % L) * L + x + 1)]
for name, g in (('H1', g1), ('H2', g2)):
    with open(f'{d}/{name}.txt', 'w') as f:
        for i, j in bonds: f.write(f'-1 {i} Z {j} Z\n')
        for s in range(1, L * L + 1): f.write(f'{-g} {s} X\n')
