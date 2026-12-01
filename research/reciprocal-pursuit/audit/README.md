# Independent audit of the reciprocal-height package

## Result

The pinned five-file package at commit `d78adb69e9fdc90cd717cf06f3d651a5d6da1dc3` passes the exact replay. Its rank-one height theorem and its complete count of **18 projective points over Q(i,sqrt(2))** are mathematically supported by the stated standard elliptic-curve inputs. No GRH or BSD premise occurs in that proof.

The original files are preserved byte-for-byte in `upstream/`; their Git blob hashes and SHA256 identities are recorded in `upstream/provenance.json`. The independent runner verifies those identities and reproduces the recorded output exactly.

## Height identities and constants

The reciprocal maps are genuine morphisms after passing to the smooth projective models. For nonzero finite x, their abscissae have equal height `2h(x)`. Zero and the two infinities are accounted for separately; they do not introduce an omitted branch.

The duplication map has homogeneous numerator and denominator of degree four. Its two supplied Bezout identities are exact, have right sides `36X^7` and `36Z^7`, and prove that there are no common zeros. Their coefficient sums give the archimedean lower-loss constant 132. Integral coefficients give the corresponding nonarchimedean estimate, and the product formula cancels 36. Thus the claimed canonical-height comparison with `c=log(132)/3` follows by telescoping.

Both addition maps `u(P+Q)=R(x)` and `u(P-Q)=R(-x)` are degree-four maps of the projective line. The two exact Bezout identities have right sides `3X^7` and `3Z^7`. Each combined coefficient sum is 36. Consequently the bound `h(R(±x)) >= 4h(x)-log36` is global, including the apparent exceptional denominators in the affine addition law. `R(0)=R(infinity)=0`.

The independent runner encloses every logarithm used in the small-height and generator arguments by a positive rational atanh series and an explicit tail. It verifies `0.69<log2<0.70`, `c<5/3`, `log7>28/15`, the diagonal ceiling below 1.304, and the coefficient-counting inequality `2 exp(c+1)<32` without floating-point decisions.

## Generator-free argument and a stronger consequence

The original Northcott count is valid. If a non-torsion point has canonical height at most `1/(2W²)`, its first W positive multiples have distinct abscissae of height at most `c+1`. Their degrees are at most d and their primitive minimal-polynomial coefficients are bounded by `32^d`. The stated count N bounds all such roots; taking `W=N+1` is contradictory. This proves the advertised field-degree-dependent bound.

The same audited addition maps support a substantially stronger rank-one result, developed in the companion extension. Write `h=h(x)`, `A=hhat(P)`, `B=hhat(Q)`, and `d0=log36`. Both A and B lie in `[h-c/2,h+c/2]`. In a rank-one canonical-height space,

`min(hhat(P+Q),hhat(P-Q))=(sqrt(A)-sqrt(B))²`.

For `h>=c/2`, this is at most `2h-2sqrt(h²-c²/4)`. Both addition-map lower bounds are at least `2h-(d0+c)/2`. Therefore

`h <= sqrt(4c²+(d0+c)²)/4 < 1.537`.

The case `h<c/2` already satisfies the same bound. This is a field-independent ceiling under the same rank-at-most-one hypothesis; it needs neither a Mordell-Weil generator nor the large Northcott ceiling. The runner verifies the last numerical comparison with rational interval bounds. This deduction preserves the rank hypothesis and does not give an arbitrary-curve theorem.

## Exact field-count proof

The rational 2-isogeny descents exhaust signed squarefree divisors of the relevant b coefficients. Their local tests include pairs primitive at 2 or 3, including the zero-coordinate cases. Every surviving class is globally realized, so the bounds give exact ranks 0, 0, 0, 1 on the four twists.

Good reduction at the two split primes 17 and 41 bounds all torsion by six; the exhibited six points attain it. The rational twist point is proved primitive using its exact duplication height and the exhaustive rational abscissa search of height below log 7.

The weighted Galois trace gives `[4]P=kG0+T` without assuming that G0 generates the full group over the biquadratic field. Its torsion remainder is allowed to run through the full six-point torsion group. Independent sign normalization is sound because the sieve tests abscissae only. Every residue point, including zero and infinity, is enumerated at all four embeddings for each of 17, 41, 73.

The exact surviving counts are 7,488, 102, 6, 4. The final four labels imply that one elliptic image is torsion. The diagonal branch is resolved separately through the four torsion abscissae of R. The excluded quadratic fields are absent from the three quadratic subfields of Q(zeta8). The sixteen affine points and two infinities therefore exhaust the curve.

## Scope clarifications for publication

1. The original source correctly limits the isogeny finiteness statement to **bounded total degree**, or **bounded depth together with bounded edge degrees**. A fixed bound on edge degrees alone does not bound an arbitrarily long isogeny walk. Preserve the source's full qualification.
2. The cusp calculations for the specified Fan–von Kanel chart are exact. The source's nonconstant-image justification can be made more direct: the sextic points `[0:i:1]` and `[-1:0:1]` map to different coordinate points e2 and e4; the quintic points `[0:-1:1]` and `[1:-1:1]` map to e2 and e1. Thus neither restriction is constant. These extra witnesses are checked in the independent runner.
3. A failed chart is a negative result for that chart. It does not show that every birational representation of the input curve fails.
4. The standard Mordell-Weil, Neron-Tate, good-reduction, rational 2-isogeny descent and biquadratic-character theorems remain mathematical inputs. This package is an exact computational replay with a conventional proof, not a proof-assistant formalization.

## Reproduce

From the reciprocal-pursuit folder:

```sh
python3 -B audit/verify_reciprocal_audit.py
```

The runner requires SymPy, executes the pinned replay with assertion checks active, compares its output exactly, verifies the rational constant bounds and extra nonconstant-image witnesses, and writes `audit/audit-results.json`.
