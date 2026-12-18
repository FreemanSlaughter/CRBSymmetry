# Computational supplement

*Cubic Homogeneous Bent Functions with Charnes-Rötteler-Beth Symmetry*

This archive contains all three programs cited in the computational supplement of the manuscript. Each runs independently and uses only the standard library. No input data files are required.

## Build and run

Extract the ZIP and open a terminal in the extracted folder. Use a C++17 compiler for the two C++ programs and Python 3.10 or later for the Python script.

    c++ -std=c++17 -O3 verify_small.cpp -o verify_small
    ./verify_small
    c++ -std=c++17 -O3 verify_seven.cpp -o verify_seven
    ./verify_seven
    python3 verify_examples.py

- **verify_small.cpp** checks the displayed seeds, the searches in ten and twelve variables, and the family in twenty-four variables.
- **verify_seven.cpp** checks the thirteen-cycle seeds and the four multiplier restrictions in Section VI-D. The largest calculation uses about 270 MiB of memory.
- **verify_examples.py** checks the three polynomial identifications with Charnes, Rötteler and Beth, the ten-variable equivalence, the Paley examples, the triple covers and the code parameters in the appendix.

Each program prints intermediate results and ends with `All checks passed.` on success. A failed check produces a nonzero exit status.
