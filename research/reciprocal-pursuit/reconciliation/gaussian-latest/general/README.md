# Terminating recognition and point computation

This package decides whether a smooth hyperelliptic curve over Q(i), presented as y²=D(x) with squarefree D of degree at least five, admits a nonconstant map to y²=x⁵−x+1. Whenever such a map exists, it computes the full rational-point set using the certified 15-point list on that target. It also computes points on an explicitly supplied rational-function pullback.

Read TERMINATION.md for the proofs, degree bounds, normalization rules, and scope. Recognition returning false proves the absence of this morphism and leaves the source point set unspecified.

The family y²=x^(5m)−x^m+1 has 15 points for m=1, 13 for m=3, 12 for even m, and 11 for odd m≥5. Its largest abscissa height is respectively 9, 2, 1, and 1. The program records the square of this height as an exact integer.

Python 3 and SymPy are the only runtime dependencies.

```sh
python verify.py
python recognize.py inputs/reciprocal.json
python recognize.py inputs/no_map.json
python gaussian_pullback.py inputs/even_nonsplit_pole.json
python gaussian_pullback.py --power 3
```

The verification runs all exponents 1 through 30 and eleven additional examples. The uniform family proof establishes the formulas for every positive integer m. The target curve's 15-point completeness theorem is the arithmetic input from the accompanying Gaussian-quintic dossier.

Input coefficient lists use ascending powers. A rational coefficient is a string or integer. A Gaussian coefficient is [real,imaginary], with each component rational. The examples include negative map recognition, a reciprocal sextic, ordinate and Gaussian coordinate scaling, finite poles, points at infinity, and cancellation of common factors.
