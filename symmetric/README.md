# Overlap at the point of continuous symmetry

At Gamma = J the exchange model has a U(1) symmetry, and -ln F contains kappa ln L with
kappa = (r-1)/2 + n_e/32 + 0.08864 n_c for r pieces, n_e ends of cuts and n_c crossings.

`overlap_symmetric.cpp` measures the overlap for the uniform trial state and for the one projected onto zero charge in the same run, with
regions that grow in K steps. It writes, per sweep, the shares of the full and the empty region without and with the zero-charge constraint.

```
c++ -O3 -std=c++20 -o overlap_symmetric overlap_symmetric.cpp
python3 check_exact.py                                   # 4x2 and 4x4 lattices against exact propagation
xargs -P 8 -L 1 ./run.sh < runs_quadrants.txt            # L beta cut warm sweeps seed K start (hours for the largest sizes)
python3 fits.py
python3 vertex.py                                        # contributions of the ends and of the crossing
python3 free_field.py                                    # free-field lattices against the formula
```

`weights/` has the biases of the regions. Without a file of biases the program adapts them during the warm-up.
