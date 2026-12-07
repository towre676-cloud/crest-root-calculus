# Recovery of the 280 pairs and the frozen transfer test

The panel selected on December 7 separates 89 of the 152 previously unmeasured pairs. The remaining 63 pairs agree at every one of its six norms. This is a transfer across mechanisms. Every held-out pair belongs to the neighbour-isometry stratum, while the selection set contained all 108 local-obstruction pairs, all 13 residual pairs and seven neighbour-isometry pairs. The split was fixed by the archived inputs, without random sampling. It measures separation within specified pairs.

| Cohort | Pairs | Separated | Missed | Individual cover counts at 77, 269, 341, 392, 444, 540 |
|---|---:|---:|---:|---|
| Previous selection set | 128 | 128 | 0 | 14, 32, 31, 59, 28, 36 |
| Previously unmeasured | 152 | 89 | 63 | 18, 21, 27, 28, 14, 25 |
| Combined | 280 | 217 | 63 | 32, 53, 58, 87, 42, 61 |

Exactly 53 of the 152 have one successful coefficient, 28 have two and eight have three. All 152 have a first ordinary difference by norm 269. For example the frozen panel misses the pair at child determinant 182,016 labelled `neighbour-068`. Its first difference occurs at 161, with counts zero and two. [All per-pair counts](frozen-validation.json)

## Reconstruction

1. The original [parent enumerator](../delay/parents.cpp) outputs the 184,803 reduced Gram matrices through child determinant 200,000. For each matrix the new sieve obtains the four isotropic lines of its conic modulo three and counts each of its four 3-neighbours through ordinary norm 96.
2. For a line represented by `v`, consider a scaled vector `x` representing `x/3` in the neighbour. If `x=3y`, membership means `B(y,v)=0 mod 3`. Otherwise `x mod 3` must lie on the given line and `Q(x)=0 mod 9`. To see sufficiency, choose a lift `w` of `v` with `Q(w)=0 mod 9`, and write `x=cw+3y`, with `c` a unit modulo three. Expanding its norm modulo nine gives `B(y,w)=0 mod 3`. This is exactly membership in the [3-neighbour construction](../delay/README.md#reduction-to-the-parent-genus). A cofactor bound encloses all vectors of scaled norm at most 864.
3. The sieve retains a partition if the two pairs of neighbour count vectors match, allowing either pairing of the endpoints. Isometric neighbours have equal counts, so every required isometry survives. The 38,374 surviving raw parents are passed through the census's local realization tests, isometry deduplication and opposite-secant orbit enumeration. Only 416 candidate partitions remain before the product and neighbour-isometry checks.
4. For every accepted pair, the receipt supplies four scaled neighbour bases and two unimodular transforms. For endpoint `v`, a displayed basis `B` has determinant of absolute value 27, and every column divided by three belongs to the prescribed neighbour. Its columns divided by three therefore generate that neighbour, since their covolume equals the parent's. The corresponding Gram matrix is `BᵀGB/9`. For each of the two partner maps the checker verifies `Uᵀ M_right U = M_left` and `|det U|=1`. The published square-count transfer then gives identical quotient spectra at all degrees, regardless of the norm cap in the search filter. The checker also verifies positivity, determinants, the mod-four norm condition, the local unit-square tests, absence of a norm-one vector, and unequal ordinary coefficients in each accepted pair. [159 exact neighbour certificates](neighbour-certificates.json)
5. Add the 121 identified rows from the [local-square receipt](../delay/local-square.json). The resulting 280 unordered pairs all have distinct identifiers consisting of the child determinant and the unordered pair of child coefficient vectors through 600. Thus no pair is counted twice even under independent changes of basis or exchange of the children. The recovered counts equal the original census in **every** determinant bin, both for all mechanisms and for neighbour isometry alone.
6. The archived 121 rows match their original inputs literally. Seven explicit parent isometries match the archived family presentations, including their secants, to neighbour rows 1, 45, 47, 52, 54, 57 and 59 in this order. Six positive-parameter presentations exchange left and right in the census coordinates. All 128 previous six-coefficient records agree after that side exchange. The other 152 row identifiers specify the holdout without using their frozen-panel scores.

## Replay

Run from this directory with Python 3.10 or newer. The certificate and the 280 published scores use only the standard library.

```sh
python score_frozen.py
```

To reconstruct the neighbour stratum from the reduced-parent enumeration, use a C++17 compiler, Python, NumPy and cypari2 with PARI/GP. Passing a different valid determinant interval to the generator reconstructs that interval's neighbour-isometry stratum. The fixed-cohort score checker targets the historical interval.

```sh
python recover_neighbours.py --output recovered.json
python score_frozen.py --certificates recovered.json
```

`recover_neighbours.py` uses the census's parent order and secant orbit representatives. A unimodular witness can vary between PARI versions. `score_frozen.py` checks the identities themselves. The archived [selection receipt](../../../recovered/2026-12-07/towre676-cloud-research-audit/quotient-panel/family-receipt.json) is checked against Git blob `62f72038d68cb189e25e99d5c300ce99560ed651` at commit `28460b9069e1c2c0391a8b3a863982a5a38b57e1`.

## Independent reconstruction from 200,000 to 300,000

The ordinary-neighbour sieve also ran independently over the entire adjacent interval. Its 212,901 reduced parents yielded 31,751 survivors of the norm-96 filter and 679 candidate partitions after the local and orbit checks. Exactly 80 partitions produced a pair of unimodular neighbour isometries. The two pipelines share the original reduced-parent enumerator, local tests, secant orbit conventions and PARI arithmetic. They select candidates using different evidence. This reconstruction uses ordinary coefficients of individual neighbours, while the full determinant-band census filters child square coefficients and settles its survivors by parent-neighbour comparison or a Sturm test.

| Child determinant interval | Recovered isometry pairs | Matches in full band receipt |
|---|---:|---:|
| $200000<D\le225000$ | 19 | 19 |
| $225000<D\le250000$ | 20 | 20 |
| $250000<D\le275000$ | 17 | 17 |
| $275000<D\le300000$ | 24 | 24 |

All 80 parent and secant identifiers agree exactly. The standard-library checker verifies all 320 scaled neighbour bases and 160 unimodular maps. It enumerates the child forms to verify the first ordinary witness and six frozen counts for every one of the 80 pairs. The other mechanisms in these bands are handled by the full square-spectrum computation. [Constructive certificates for the new interval](neighbour-200000-300000.json)

```sh
python check_band_neighbours.py band-225000.json band-250000.json band-275000.json band-300000.json
```

To reconstruct the witnesses from the parent stream, use the dependencies listed above.

```sh
python recover_neighbours.py --low 200000 --high 300000 --output rebuilt-band-neighbours.json
python check_band_neighbours.py --certificates rebuilt-band-neighbours.json band-225000.json band-250000.json band-275000.json band-300000.json
```
