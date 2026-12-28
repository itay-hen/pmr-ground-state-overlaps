# Direct estimation of ground-state overlaps

`overlap_direct` measures the squared overlap of the ground states of two Hamiltonians in one simulation, with no
interpolation between the Hamiltonians.

## Estimator

Let |A> = exp(-beta H1/2)|+> and |B> = exp(-beta H2/2)|+>. Two copies of each are joined at an interface. For a set R of sites,

    Z_R = <A|<B| SWAP_R |A>|B>,     F_beta = Z_all / Z_empty = |<A|B>|^2 / (<A|A><B|B>) .

The program samples the sum over nested regions R of eta_R Z_R, from the empty set to all the sites. In every sweep it
computes the weights of all regions for the present configuration, records their normalized shares Y_R, and draws the next
region from them. Then ln F = ln <Y_all>/<Y_empty> - ln eta_all/eta_empty, and the whole profile Z_R comes along. The biases
eta are adapted during the first four fifths of the warm-up and then frozen.

A configuration has two basis states at the interface and four open PMR operator sequences with free ends, whose weights are
exponential divided differences. No imaginary times belong to it.

## Updates

| option | update | models |
|---|---|---|
| default | local moves and a block heat bath | any Pauli Hamiltonians |
| `--no-block`, `--no-moves` | only one of the two (`--no-moves` alone need not be ergodic, use it for tests) | |
| `--cluster` | graph clusters | Z, ZZ (any sign), X and XX (any positive hopping weight) |
| `--cluster-and-local` | both | as above |

* Local moves: insertion and removal of single operators near a free end and of equal pairs anywhere, swaps, replacement of part
  of a cycle of generators by the rest with operators in between, loop and segment exchange, pairs across the interface,
  passage of operators through the interface, and flips of sites, of severed pieces, of regions and of everything. Moves in one
  sequence can be composed before a single test. Runs start in turn from random and annealed states.
* Block heat bath: times are drawn from their exact conditional law, the history of a small block is redrawn, and the times are
  discarded. Amplitudes may depend on the state.
* Clusters: the same lift to times, then a graph for every vertex, with relations of either sign between spins. The shares
  are counted from the graph, which lowers the noise.

`--pieces` interchanges whole connected pieces of H2 one after another, `--pair` uses only the empty and the full region, and
`--regions K` uses K steps. The default adds one site at a time. `--no-slide` switches off the passage of operators through the interface, for comparison only. Use `--pieces` on large lattices, where a region that cuts
through a piece has a very small Z_R.

For the bipartite exchange model on very large lattices the program in [`../ddwords`](../ddwords) also measures the overlap
directly. It exchanges clusters between the replicas in shuffled sequences and is the more efficient of the two there.

## Use

```
direct/build.sh                       # -DNMAX=256 for more than 64 spins
python3 tools/make_model.py --Lx 4 --Ly 4 --vcut 2 --hcut 2 --out models/4x4
direct/build/overlap_direct models/4x4/H1.txt models/4x4/H2.txt --beta 8 --warm 3000 --sweeps 12000 --runs 12 --threads 4 --cluster --out runs.jsonl
python3 direct/exact.py models/4x4/H1.txt models/4x4/H2.txt 8 exact.json      # up to about 20 spins
python3 direct/analyze.py runs.jsonl exact.json
```

A Hamiltonian file has one term per line, `coefficient site P site P ...` with P = X, Y or Z and sites counted from 1. Off-diagonal
terms must have nonpositive matrix elements for positive weights. Otherwise the program samples the modulus and reweights, and
`mean_phase` reports the average sign. Every run writes one JSON line with its seed, biases, acceptances, round trips between
the empty and full regions (`trips`) and 32 bins of the shares. Errors come from the scatter between runs. Check that every run
has several round trips. `--checkpoint F` and `--resume F` save and continue the runs.

## Checks

`direct/tests/run_checks.sh` compares the divided differences with exact integer arithmetic and every region of eight models with
exact diagonalization. The models include frustrated couplings with fields, state-dependent hops and a sign problem.

## Runs of the article

`article_runs.sh OUTDIR` repeats the runs of the first table and of the region profiles, with the parameters in `article_runs.txt`
and the Hamiltonians in `models/`. A single entry is selected by its name, e.g. `article_runs.sh out ring-4-cluster`.
`chain_reference.py` gives the free-fermion values for the chains.
