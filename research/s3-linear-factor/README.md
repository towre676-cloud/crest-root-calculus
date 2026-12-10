# Crest-Root S3 — exact linear-factor rational-point solver

**10 December 2026 · 350 further all-height classifications · 1,709 of 3,724 labeled curves complete.**

This research edition supplies a substantially faster exact search for rational points on the six-root genus-two family. For a fixed branch configuration and finite determinant-prime support, it replaces a quadratic scan through height-bounded numerator-denominator pairs with an essentially linear-size meet-in-the-middle enumeration of **two supported squareclasses**. A second, different pair of branch factors gives an independently generated list. Where those necessary lists have empty intersection, the complete rational-point classification follows without a numerical or perfect-square test.

## What the symbols mean

A curve has the equation `y²=A (z²-r1²)(z²-r2²)(z²-r3²)`. The six rational branch points are the three positive and three negative values `z=±r_i`, all with `y=0`. `A` is a nonzero signed squarefree integer. We scale `z=m*(a/b)` with coprime positive integers a<=b. A previously proved effective rank-one height theorem ensures `b<=B` for every nonbranch rational point in this fundamental domain. The present algorithm finds all points permitted by that theorem, rather than merely observing points up to an arbitrary search limit.

The **new** mathematical proof and eight exact applications are in [FACTOR_SQUARECLASS_THEOREM.md](FACTOR_SQUARECLASS_THEOREM.md). It relies on the separately verified 2-Selmer rank upper bounds, the rational S3 group action, the Fricke coordinate isomorphisms and the exact Sylvester-Bézout stopping heights from the stacked predecessor PRs [#50](https://github.com/towre676-cloud/crest-root-calculus/pull/50), [#51](https://github.com/towre676-cloud/crest-root-calculus/pull/51), [#52](https://github.com/towre676-cloud/crest-root-calculus/pull/52) and [#53](https://github.com/towre676-cloud/crest-root-calculus/pull/53). No inference to higher-rank cases is made.

## Results and exact scope

| Original integer q | Chart q' | Original Selmer-3 twists newly closed | Height B | Pairwise primitive residues | Intersection |
|---:|---:|---:|---:|---|---:|
| 8 | 8 | 54 | 14,465,988 | 47 / 73 | 0 |
| 11 | 11 | 42 | 2,085,296 | 7 / 9 | 0 |
| 12 | 13/3 | 47 | 2,142,423 | 4 / 10 | 0 |
| 13 | 13 | 35 | 4,707,635 | 7 / 26 | 0 |
| 17 | 17 | 38 | 5,544,669 | 5 / 28 | 0 |
| 18 | 19/5 | 43 | 23,353,093 | 54 / 70 | 0 |
| 21 | 11/3 | 53 | 1,569,447 | 4 / 8 | 0 |
| 27 | 7/2 | 38 | 5,483,788 | 15 / 13 | 0 |

Every newly closed list consists of exactly the six rational branch points. **350 newly closed labeled equations** add to **1,359 predecessor** completed lists. The 3,724-case source census contains 1,691 Selmer-dimension-three rows; **1,043** of these and **972** higher-Selmer rows remain open. Labeled equations are not necessarily pairwise nonisomorphic.

## What to run

The package is an exact, executable source supplement. Python 3.11+ is needed for quick verification. The full source replay also uses a C++17 compiler and the header-only Boost multiprecision library. The symbolic height-certificate regeneration additionally uses SymPy 1.14.

```sh
bash REPLAY_COMMANDS.sh                   # checks manifest, all exact receipts, positive-point controls
bash REPLAY_COMMANDS.sh full 4            # additionally recomputes all 28 exhaustive C++ blocks
python replay_full.py --q 21 --jobs 2    # the 53-twist q21 proof only (compile sieve first)
```

The **positive controls** are indispensable: at every nondegenerate branch parameter q, `A=1` has the rational nonbranch point `(z,y)=(m,8*m³)`. The test also finds the nonbranch rational point `(z,y)=(3,144)` on the **nontrivial squarefree twist A=6** of the deliberately chosen toy model with roots `(6,5,1)` and m=3. Those point-producing tests rule out an always-empty or sign-reversed implementation.

Use `verify_dual_factor_receipts.py` to see which of the 28 stored raw logs supports each completed row. That independent verifier reconstructs the **entire** signed-Selmer input lists from the original source, checks complete index partitions, source hashes, exact Bézout height limits and rational Fricke chart parameters, verifies each logged primitive numerator and denominator, all 24 Legendre tests and signed squareclass supports, and proves the two candidate intersections empty. The program does not silently add missing twist cases.

## Worked q=21 example

The Fricke-equivalent search chart has branch roots `(154,105,6)`, scaling `m=42`, height upper bound `1,569,447`, and twist parameter `A'=-A`. After removing common square factors the six linear forms are

```text
3a-11b, 3a+11b, 2a-5b, 2a+5b, 7a-b, 7a+b.
```

Their pairwise determinant primes are exactly `{2,3,5,7,11,37}`. The first choice of opposite factors `(3a±11b)` leaves **four** primitive local candidates across all 53 signed twists; the independent choice `(2a±5b)` leaves **eight**. Neither list has a point in common with the other. The 53 complete rational-point lists on the original integer `q=21` family follow from this empty intersection and the source's exact global height bound. The source implementation consumes about **3.5 MB** of resident memory on this case and the first and second full enumerations took roughly **7 and 12 seconds** respectively on the measured host; this is a reproducible engineering observation, not a universal performance guarantee.

## What is still open

The remaining 1,043 source rows with elliptic Selmer dimension 3 are the next targets for the factorized solver. Their height bounds may be much larger and the bad-prime support sets may be more expensive, so practical termination times vary. Higher-Selmer cases remain outside the verified rank-at-most-one stopping theorem unless independently stronger rank bounds are proved. A uniform bound for all genus-two curves over arbitrary number fields is **not** claimed. This work is an unrefereed technical research contribution; originality relative to the broader 2-descent and S-unit literature remains to be assessed.
