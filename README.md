# Ground-state overlaps for arbitrary Hamiltonians

Code for G. Kohanim and I. Hen, *Calculating ground-state overlaps for arbitrary Hamiltonians*.

The squared overlap F of the ground states of two Hamiltonians H1 and H2 is measured directly, in a single simulation. Two copies
of each projected state, |A> = exp(-beta H1/2)|+> and |B> = exp(-beta H2/2)|+>, are joined at an interface, and the two states
are interchanged on a region R of the system,

    Z_R = <A|<B| SWAP_R |A>|B> ,      F = Z_all / Z_empty .

The simulation uses the permutation matrix representation (PMR) and samples R together with the sequences of permutation operators, whose weights are exponential divided differences. The relative
weights of the empty and the full region give the overlap. The estimator is the same everywhere. The updates depend on the model.

| Folder | Updates | Models |
|---|---|---|
| [`direct`](direct/README.md) | local updates and graph clusters, regions growing by spins or by pieces | any pair of spin-1/2 Hamiltonians, with the signs of the weights included in the measurement if there is a sign problem; clusters for Z, ZZ, X and XX terms |
| [`ddwords`](ddwords/README.md) | exchange of clusters between the two states in shuffled sequences | bipartite exchange model with severed bonds, used up to 256 x 256 spins |
| [`symmetric`](symmetric/README.md) | graph clusters, regions growing by parts of pieces, trial state with zero charge | the exchange model at Gamma = J, and the free-field calculation of the logarithmic term |

## Quick start

A C++20 compiler and Python 3 with NumPy and SciPy are required (mpmath for one of the tests).

```
direct/build.sh
python3 tools/make_model.py --Lx 4 --Ly 4 --vcut 2 --hcut 2 --out model
direct/build/overlap_direct model/H1.txt model/H2.txt --beta 8 --warm 3000 --sweeps 12000 --runs 12 --threads 4 --cluster --out runs.jsonl
python3 direct/exact.py model/H1.txt model/H2.txt 8 exact.json
python3 direct/analyze.py runs.jsonl exact.json
```

The last command compares ln F, and every intermediate region, with exact propagation (ln F = -1.538872).

## Tests

```
direct/tests/run_checks.sh          # divided differences, eight models against exact results, checkpoints
python3 tests/test_ddwords.py -v    # transition law, shuffle identity, exact overlaps
python3 tests/restart.py            # restarted runs are byte-identical
```

## License

MIT, see [`LICENSE`](LICENSE).
