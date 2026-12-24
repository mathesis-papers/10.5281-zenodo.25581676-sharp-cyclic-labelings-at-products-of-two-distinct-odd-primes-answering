Sharp cyclic labelings at products of two distinct odd primes — Answering Gupta et al.'s classification question
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Compile the six-page note with Tectonic 0.17.0 in this directory
    tectonic note.tex
Alternatively, run pdflatex note.tex twice with Latin Modern and xurl.
All references are in note.tex.

Theorem 1 classifies fixed cyclic labelings at order pq. The Lean links on
page 6 lead to the equivalence and the definition of sharpness. The cycle
criterion, degree count, edge edits and projector formulas in Corollaries
2 through 5 have written proofs.

With Python 3.10 or later and its standard library, run
    python3 count15.py
Use the default Python settings with assertions enabled. The program
enumerates all nonempty subsets of the 15 residues for each multiplier.
The four families have sizes 127, 31, 63 and 0. Their union has 217
matrices, four of which have two multipliers. Exhaustiveness for sharp
graphs follows from Theorem 1. Each Fourier column is checked over the
integers modulo the fifteenth cyclotomic polynomial. The program also
tests the cycle identity, repeated rows, and the degree polynomial.
Degrees 2, 4, 6, 8, 10, 12 and 14 have counts 18, 46, 63, 55, 27, 7 and 1.

For the edit formula, compare each test graph directly with all 217 edge
sets. The 23,209 distinct test graphs comprise the sharp list, all one-edge
changes to the list, all one-edge graphs and all nonempty initial segments
of the lexicographically ordered pairs of vertices. For each of the three
admissible multipliers the program evaluates the bound using integer class
counts scaled by 15. These tests cover a subset of the graphs of order 15.

SHA-256 of the program's standard output with LF line endings
e4c3ae7b4e9ec3e9bebc25f3f23c027f1823c62e7c4b4fe4b8ffc067ea38c973
