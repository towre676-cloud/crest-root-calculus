# The Gaussian quintic, its full auxiliary group and terminating families

For the smooth projective curve C given by y²=x⁵−x+1 over K=ℚ(i), the complete point set has 15 elements. The auxiliary elliptic curve over F=K(t), t⁵−t+1=0, has the full Mordell–Weil group

    E(F) = ℤG ⊕ ℤP₂ ⊕ ℤP₄.

The distinguished class-2 torsor and the specific higher cover from the point-count proof have exhibited F-points. The latter maps to P₂+2G+2P₄. All eight 2-Selmer classes have explicit global representatives. The 2-primary part of the Tate–Shafarevich group vanishes. At every n≥1 the Kummer map identifies Sel^(2ⁿ)(E/F) with (ℤ/2ⁿℤ)³.

The conclusions use the prior unconditional Selmer upper bound. The new point equations, independence, exact local and global height inequalities, saturation, and higher-cover point are independently replayable. The class-group conditionality in the early EM80 report has already been removed by the earlier project certificate included here.

## Read the proof

Start with **Gaussian-quintic-rank-torsors-and-termination.pdf**. Its nine pages give the rank argument, complete index proof, covering consequences, precise scope of the stopping theorem and full exact coordinates of the three generators.

The `rank` folder supplies a standard-library Python verifier and the eight class representatives. `basis/FULL-BASIS.md` gives every step of the height proof, with `basis/INDEPENDENT-AUDIT.md` recording a separate check. `four-cover-point` gives the fixed four-cover's actual point and signed elliptic image. `saturation` contains an additional independent verification at all 168 primes through 997.

The `prior` folder contains **Gaussian-quintic-complete-replay.zip** with the full earlier 15-point proof and all prior input archives. Its historical notes record the state at their time of writing. The current report and this README give the completed auxiliary rank and torsor results.

## Replay

With Python 3.10 or later, including Python 3.11 on Windows, run

    python -B verify.py

This verifies file integrity, the new exact points and covering identities, all eight binary class representatives, and the finite arithmetic comparison proving the Gaussian count. It uses Python's standard library.

For the complete reconstruction, use an environment with PARI/cypari2 and SymPy, then run

    python -B verify.py --rebuild

This additionally rebuilds the previous local dyadic comparison, computes the local reduction data, checks the rational height inequalities and subgroup index, verifies the exact fixed four-cover point, rechecks saturation through 997, and exercises the general recognition and family solvers. It requires ordinary Python with assertions enabled. The packet was replayed with PARI 2.17.2 and SymPy 1.14.0.

Each component can also run independently. The basis component uses `python basis/replay.py`. The four-cover and independent saturation components each have a local `verify_*.py` and README. The uniform height bound itself proves that E(F) has no nonzero torsion.

## A class with guaranteed termination

Every smooth projective K-curve Y with a nonconstant K-map to C has a terminating complete census. Every rational point lies in the inverse image of the known 15-point set, and each fibre has finitely many exact solutions.

For a hyperelliptic input y²=D(x), `general/recognize.py` also decides existence of a map to C by finitely many zero-dimensional coefficient systems. Its domain is squarefree D of degree at least five. A successful recognition returns the map and the complete rational point set. `map_exists=false` means that this particular target does not receive a nonconstant K-map from the input curve. Its proof is in `general/TERMINATION.md`.

The rational-pullback solver `general/gaussian_pullback.py` takes R=U/V and determines all rational points on the smooth projective normalisation of y²=R(x)⁵−R(x)+1. It includes ramification, poles, even-degree infinity branches and cancellation of common factors. Coordinates and squared Gaussian heights are exact. Input coefficients are rational values or `[real, imaginary]` pairs, in ascending powers.

For the family C_m given by y²=x^(5m)−x^m+1, the exact formulas hold for every integer m≥1.

| Exponent | Number of K-points | Sharp maximum abscissa height |
|---|---:|---:|
| m=1 | 15 | 9 |
| m=3 | 13 | 2 |
| m even | 12 | 1 |
| m odd and at least 5 | 11 | 1 |

The genus is floor((5m−1)/2), so these curves have unbounded genus. The proof covers every exponent. `verify_family.py` replays exponents 1 through 30 and the independent audit tests coordinate changes, negative recognition, and pole boundary cases.

## General scope

A universal proof of termination for arbitrary curves of genus at least two remains open. The fixed-target recognition test can terminate with the determination that the input curve has no map to C. In that case this method supplies no rational-point census for that input. The current exact conclusions concern the solved quintic, its auxiliary elliptic curve, and the finite-map class described above.

The numerical regulator in `basis/gram60.json` is supplementary. The proof of a full basis uses strict rational inequalities and exact finite-field checks. Its height normalisations are documented in the proof.
