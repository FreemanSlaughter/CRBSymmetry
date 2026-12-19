# CRB symmetry

Computational supplement to *Cubic Homogeneous Bent Functions with Charnes-Rötteler-Beth Symmetry*.

For each integer `n >= 2`, set `q = 2n - 1`. The directed cycle on `q` vertices gives a homogeneous cubic bent function on `4n` variables with a transposition and a disjoint cycle of length `4n - 2`. Section VII gives the proof. The programs below reproduce the examples and finite searches.

## Generate an example

Use Python 3.10 or later. No third-party packages or input files are required.

    python3 verify_crb.py --n 7 --export n7.json

The output contains two 28-variable polynomials, each with 884 terms. Their Γ-ranks are 54 and 56. The JSON file contains an `examples` array. Each entry gives `n`, `q`, the variable count, the affine dimension, and the ANF of `H`. The companion `H_tilde` is included for `n >= 3`. Each triple `[i,j,k]` represents the product of those three variables. Add the products modulo two. Coordinates are numbered from one, with `x_1 = a`, `x_2 = b`, and `x_(3+j) = z_j` for `0 <= j < 2q`.

## Reproduce the calculations

Run the commands from the directory containing all six source files. The C++ programs require a C++17 compiler. Each program ends with `All checks passed.` on success and returns a nonzero exit status on failure.

    python3 verify_crb.py
    python3 verify_overlap.py
    python3 verify_examples.py

    c++ -std=c++17 -O3 verify_walsh.cpp -o verify_walsh
    ./verify_walsh
    c++ -std=c++17 -O3 verify_small.cpp -o verify_small
    ./verify_small
    c++ -std=c++17 -O3 verify_seven.cpp -o verify_seven
    ./verify_seven

Allow about 280 MiB of memory for each of the two largest programs, `verify_walsh` and `verify_seven`. Run them one at a time on machines with limited memory.

### General construction and comparison with the searches

- **verify_crb.py** expands the three sums of Goodell and Slaughter and the paired-coordinate expression independently. It checks the cyclic action, the monomials that ensure connectedness, the two operator ranks, the term counts, Γ-ranks and orbit counts in Table VII.1 for n from 2 through 12. It also enumerates every slope through n = 9. The base and companion have the same slopes. Use `--n N` for another individual value. Polynomial expansion becomes expensive as N grows.
- **verify_overlap.py** imports `verify_crb.py` from the same directory. It checks both formulas and the operator ranks for all 4, 122 and 364 admissible connection sets at q = 5, 11 and 13. In 24 variables exactly 32 of the 128 solutions fixed by the extra multiplier belong to these cyclic families in the displayed coordinates. This intersection has 16 functions of each weight 792 and 1232. It is distinct from the choice of 32 representatives in Section VI-C.
- **verify_walsh.cpp** computes all Walsh coefficients directly from the ANF for the six base functions with 2 ≤ n ≤ 7 and the five companions with 3 ≤ n ≤ 7. It also checks the two expressions on all inputs of weight at most three, which determine a cubic. For the largest case alone, run `./verify_walsh 7`. Both spectra contain 134,225,920 coefficients equal to 16,384 and 134,209,536 equal to −16,384.

### Interleaving and restricted searches

- **verify_examples.py** checks the identifications with Charnes, Rötteler and Beth, the ten-variable linear equivalence, the Paley examples, the triple covers and the code parameters in the appendix.
- **verify_small.cpp** checks the displayed seeds, the ten- and twelve-variable searches, and the 128 functions in 24 variables.
- **verify_seven.cpp** excludes thirteen-cycle seeds and the four additional multiplier actions from Section VI-D. The CRB conjecture requires neither a seed decomposition nor an extra multiplier. The directed cycle gives a solution at n = 7 with the required symmetry.

## Sources

C. Charnes, M. Rötteler and T. Beth, “Homogeneous bent functions, invariants, and designs,” *Designs, Codes and Cryptography* 26 (2002), Conjecture 1, p. 150. [DOI](https://doi.org/10.1023/A:1016509410000)

B. Goodell and F. Slaughter, *Homogeneous Cubic Bent Functions with the Symmetry of the Charnes–Rötteler–Beth Conjecture*, Dead Math Society research preprint DMS-2026-08, December 18, 2026. The programs implement the cyclic case of Definition 3.1 and Theorems 3.2, 4.1 and 4.2.

Correspondence — Freeman Slaughter, University of South Florida, fslaughter@usf.edu
