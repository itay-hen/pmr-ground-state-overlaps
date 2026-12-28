# Exchange of clusters between the two states

The estimator is the one of [`../direct`](../direct/README.md) with two regions, the empty one and the entire system. The spin
reversals described below supply the ratio 2^(r−1) of their biases, r being the number of severed pieces.

This driver measures a squared overlap entirely on ordered permutation words.
There is no array of imaginary times, no integration over residence times in the
sampler, no Trotter step and no sampling of a continuous auxiliary field.
The acceptance test uses **exponential divided differences**. Temporary
diagonal letters are discrete proposal variables. They are discarded after
the test, including on rejection.

## One permutation word for two copies

Let A be the connected square lattice and B the same lattice with one or
both central lines of bonds deleted. Use unit ZZ coupling, 0 < Γ ≤ 1,
open boundaries and the uniform trial state. The bond Hamiltonian is
Hₑ = ZᵢZⱼ − Γ XᵢXⱼ. Conjugating −Hₑ by X on one sublattice gives
ZᵢZⱼ + Γ XᵢXⱼ. Add the identity on each
retained bond, giving diagonal coefficient 2 on equal spins and zero
otherwise. The scalar shifts cancel in the fidelity.

On each side of the midpoint apply the sum of the two shifted generators
acting on separate copies to the product trial state for length t = β/2.
One PMR letter specifies **both** a spatial bond and the copy on which XX
acts. In the code its low bit is the copy index. This is a single permutation
on the doubled spin space.

A configuration on one side consists of the starting bit string and an
ordered list of q physical letters. Its diagonal nodes x₀,…,x_q are twice
the total number of aligned retained bonds across both copies before the
first letter and after each successive letter. Write Dₜ(x) for the divided
difference of u ↦ exp(tu) at these nodes, including repetitions. Then

    W(C) = Γ^q Dₜ(x₀,…,x_q).

For fixed words on the two copies, the tagged list is a shuffle of the two
words. The algebraic identity underlying the construction is

    Dₜ(a₀,…,a_p) Dₜ(b₀,…,b_r)
      = sum over shuffles π of Dₜ(a_i + b_j along π).

To prove it, form upper bidiagonal matrices U,V with diagonals a,b and
unit superdiagonals. The upper-right element of exp(tU) is Dₜ(a), and
likewise for V. Apply exp(t(U ⊗ I + I ⊗ V)) = exp(tU) ⊗ exp(tV).
Every directed walk between opposite corners of the product grid is a
shuffle, with unit hop weights. Its diagonal nodes are a_i + b_j. This
also proves the formula for coincident nodes. No ordering factors are missing.

The two sides are separate words. They meet at an explicit midpoint
with either straight or crossed pairing. We do not sum an unknown handover
index within one concatenated word in this implementation. The two words
are the PMR expansions on the two sides of the overlap. The shuffle is
what permits exchanges between replicas without introducing times.

## Discrete cluster proposal

The difficulty is that Dₜ couples the entire word. Use a factorized
reference law **only for proposing a new word**. For the current nodes
choose the unique λ > max x satisfying

    sum_j 1/(λ − x_j) = t.

The left side decreases continuously from infinity to zero. Any deterministic
choice above the maximum gives a valid proposal with its matching correction.
This choice centers the proposal as explained below. The scalar λ is
calculated from the word and is never sampled.

In the gap corresponding to x_j, each available aligned tagged bond may
be proposed as a diagonal letter with probability 2/λ. Stop the gap with
probability (λ − x_j)/λ. Repeat until a stop, including a stop after the
last physical letter. If n is the resulting length, the probability of
this particular ordered decoration is

    Q(Y | C) = 2^(n−q) ∏_j(λ−x_j) / λ^(n+1).

There is no factorial or count of placements here. Y specifies each letter
and whether it is physical or diagonal. Deleting diagonal letters gives
C uniquely. Each gap is normalized by a geometric series.

On the decorated list define the reference weight M(Y) = Γ^q 2^(n−q).
The physical target times the proposal probability factors exactly,

    W(C) Q(Y | C) = M(Y) R(C,n)
    R(C,n) = Dₜ(x) ∏_j(λ−x_j) / λ^(n+1).

This factorization separates the nonlocal DD from the graph construction.
In particular, λ must be recomputed from the candidate nodes in the reverse
factor. Holding it at the old value would in general give the wrong ratio.

The following two operations preserve the reference law at fixed n on each
side. They act on ordered lists only.

### Recolor the two words at fixed join

Each diagonal letter has three possible breakups. Join the two lower legs
and the two upper legs separately with weight Γ, cross-connect opposite
legs with weight Γ, or tie all four legs together with weight 2(1−Γ).
Each link enforces equal spins in the staggered basis. The weights add to
2 on aligned diagonal letters. A physical XX letter has exactly one
admissible breakup with weight Γ. It is the first for equal incoming
bits and the second for unequal bits. Join the midpoint legs according to
the current sector, recolor all components by independent fair bits, then
read the physical/diagonal flag of each letter from the new colors.
This is a two-block Gibbs step, reversible for M.

### Exchange replica labels and the midpoint join

At an ordinal gap mark site i as a disagreement when its A and B bits
differ. An exchange bit is constant on each uninterrupted sequence of
disagreement at a site. A pin on each side denotes a physical exchange
bit fixed at zero. The following rules ensure that a tagged bond always
remains legal.

| Letter | Constraint and action |
|---|---|
| Physical XX | Each endpoint toggles disagreement. Link the two disagreeing legs, one at each site. Exchanging them transfers the letter to the other copy. |
| Diagonal, both sites disagree | Link them so alignment is preserved. The tag stays fixed. |
| Diagonal, one site disagrees | The tag must switch exactly when that site is exchanged. |
| Diagonal, neither disagrees | No constraint or change. |
| Bond missing in B | Pin any decision that would transfer a letter to B. |

Let c indicate a change of join. Where the two copies disagree at the
midpoint, the left and right physical exchange bits must differ by c
modulo two. Use the exchange bit on the left as graph color, and the
exchange bit XOR c on the right. Join the corresponding midpoint nodes
by equality edges. The pin colors must be 0 and c. Connected pins force
c = 0. Otherwise both values have equal numbers of free colorings when
both symmetry representatives are allowed. Pick either with probability
one half, then assign independent fair bits to the unpinned components.

The exchange preserves every disagreement indicator, the ordered bond
indices and the physical/diagonal flags. The same constraints are therefore
present in reverse. Each choice of bits has an inverse with the same
probability. M is unchanged, giving reversibility for the exchange step.

### Symmetry and normalization

In the straight sector the B copies on both sides can flip together on
each of the r disconnected pieces. Choose a representative by maximizing
agreement with A at the left midpoint in each piece, breaking ties by
agreement at the first site in row-major order. There are exactly 2^r
preimages per representative. In the crossed sector flip the entire B
left and A right together to impose the first piece's condition, giving
two preimages. If any remaining condition fails, exchange within the
crossed sector is still allowed, but the straight join is unavailable.

The diagonal nodes and graph breakup probabilities at fixed join are
invariant under these flips. The recoloring step followed by choosing
the representative is therefore reversible on representatives. The
exchange preserves the disagreement pattern, so the condition for
switching is the same in reverse. In this reduced ensemble, the ratio
of crossed to straight partition sums is 2^(r−1) F_β, where F_β is
the squared overlap of normalized projected states. We report

    ln F_β = logit(mean of the post-test crossed indicator) − (r−1) ln 2.

The correction is ln 8 for quadrants and ln 2 for a vertical cut. Record
every step, including rejections. The proposal's join and its acceptance
probability alone are not measurements of F.

### Correcting the proposal

Choose the order of recoloring and exchange by a fair coin. Each operation
is reversible for M on the representatives. The adjoint of their composition
is the reverse composition. Their equal mixture K is consequently reversible
for the product of the reference weights. For a decorated proposal Y → Y′
accept with probability

    min(1, ∏_{s = left,right} R(C′_s,n_s) / R(C_s,n_s)).

Indeed, the accepted forward and reverse fluxes both equal the common
reference flux times the minimum of the two products of R. Finally sum
over all decorations. Since Q is normalized, the stationary law on words
is exactly the product of the exponential DD weights on the allowed
representatives. No post hoc importance weights occur.

At finite volume there is positive probability of drawing no diagonal
letters, applying the identity exchange and recoloring all graph components
to zero. This removes all physical letters. At that empty state both joins
are available. Detailed balance supplies the reverse connections. An
identity step has positive probability. This support argument gives no
quantitative bound on mixing. Resource guards abort a run rather than
discarding oversized proposals and continuing.

## Evaluating high-order divided differences

The DD calculation is a discrete series calculation. No simplex or contour
integral is used as an input. Set a = min x, y_j = x_j − a and s = λ − a.
The complete homogeneous symmetric functions h_m have generating function
∏(1 − y_j z)⁻¹. Applying the divided-difference functional to the exponential
power series gives

    Dₜ(x) = exp(ta) sum_{m≥0} h_m(y) t^(q+m)/(q+m)!.

The following identity rescales the positive coefficients. Introduce the
formal probability generating functions of a Poisson variable P of mean
s t and independent geometric variables G_j with probabilities
Pr(G_j=k) = (1−y_j/s)(y_j/s)^k, k ≥ 0. These variables are never sampled
in the evaluator. Multiplying coefficients at equal indices gives

    B = exp(−tλ) Dₜ(x) ∏_j(λ−x_j) = s Pr(P−q−sum G_j = 0).

Only log B, λ and n enter the test. The log correction is computed by
differencing log B, plus t(λ′−λ) − (n+1) log1p((λ′−λ)/λ).
The chosen λ minimizes exp(tλ)/∏(λ−x_j). With this choice the mean
augmented proposal length is tλ−1. The expression for B holds for every
λ above the largest node, even when the root is computed approximately.

The fast evaluator groups equal nodes and uses the finite roots-of-unity
filter on the probability series of Y = P−q−sum G_j. The average of
E[z^Y] over the K-th roots is exactly the sum of probabilities for
Y divisible by K. The bias before roundoff is bounded by Pr(|Y| ≥ K).
For h > 0 inside the geometric moment domain, choose K so that

    exp(−hK) (E[exp(hY)] + E[exp(−hY)]) ≤ 2 exp(−48)/sqrt(Var Y).

The two moment generating functions are elementary products. The omitted
frequencies are bounded using the modulus exp(−s t(1−cos θ)) of the
Poisson factor. Geometric factors have modulus at most one. A large
denominator shortcut skips terms below 10^−35. The code checks a
relative truncation budget of 10^−12, apart from floating-point roundoff.
A constant node list uses the confluent exponential formula. The direct
real coefficient recurrence in the tests provides an independent check
on long words.

On bounded-degree grids the graph and word work is near-linear in N plus
the augmented list length, including expected label selection work. The
DD evaluation has additional cost depending on the number of distinct
nodes, the filter length, multiplicities and the number of modes retained.
No claim of a size-independent acceptance or asymptotic cost follows.

## Checks on the transition law

The small-system suite includes an exhaustive check on the three-site
open chain at Γ = 1/2, t = 5/8, one diagonal or physical letter per side.
One bond is deleted and one is shared. It enumerates all canonical
decorated states in this fixed-length block. A binary tape enumerates
every graph and color decision of the actual C++ operations. It checks
normalization, both reference fluxes and the symmetrized product kernel.
For the corrected flux, the test evaluates physical weights directly
using the elementary zeroth- and first-order exponential DD formulas and
the independently evaluated probability of the decoration. The same test
measures the imbalance without the correction. This finite check complements
the general balance argument above.

Other tests compare unshifted dense propagation for the overlap and the
derivative with respect to log Γ for the mean physical order. An independent
power series supplies short-word checks. Marked proposals are
replayed independently and shuffle sums are enumerated. The separate
series test computes real rescaled complete homogeneous coefficients on
long words without the fast evaluator's complex arithmetic.

## Reproduction

Run from the repository root. The driver needs C++20. Analysis uses Python,
NumPy and SciPy. The high-precision check additionally needs mpmath. Each
plan has twelve seeds per row, spaced by 103. Starts 0–2 denote random,
staggered and alternating-block spins in the straight join, 3–5 in the
crossed join. Both replicas start with matching spins and empty words.
The two β arguments are the projection lengths of the two states and must be equal.

```sh
c++ -std=c++20 -O3 ddwords/main.cpp -o /tmp/pmr-words
/tmp/pmr-words 8 8 8 8 .8 quadrants 2048 8192 3 18791 > single.csv
python3 ddwords/run.py /tmp/pmr-words ddwords/plans/plan.json main-runs --workers 4
python3 ddwords/analyze.py main-runs main-results.json
python3 tests/test_ddwords.py -v
c++ -std=c++20 -O3 ddwords/ddcheck.cpp -o /tmp/pmr-dd
python3 ddwords/check_dd.py /tmp/pmr-dd
c++ -std=c++20 -O3 tests/ddword_series.cpp -o /tmp/pmr-series
/tmp/pmr-series
```

The plans in `ddwords/plans` contain all the runs of the article. `plan`, `controls`, `small` and `long` cover the
lattices up to 32×32, `large`, `large16` and `projection` those from 48×48 to 96×96, `grids` 128×128 and 192×192,
`confirm96` the independent repetition at 96×96, and `couplings` the runs at other values of Γ and with the vertical cut
up to 256×256. Use a fresh output path for each call. The largest lattices take many
CPU hours. `checkpoint.cpp` is a restartable driver for the same sampler, and `python3 tests/restart.py` checks that a
restarted run reproduces an uninterrupted one byte for byte.
The side orders q_l,q_r refer to the two doubled words. The decorated lengths
n_l,n_r are for the proposals. The statistical unit is a whole independent
run. Block errors, starting families and split diagnostics supplement the
between-run errors. All estimates are at finite projection length.
