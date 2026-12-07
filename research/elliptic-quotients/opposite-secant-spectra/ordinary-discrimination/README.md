# Exact ordinary discrimination of equal elliptic quotient spectra

The six ordinary norms **77, 269, 341, 392, 444, 540** distinguish **89 of the 152 held-out pairs** from the December 7 census. The other **63** have exactly the same six coefficients on both sides. A first-difference algorithm separates all 280 original pairs and all 133 additional pairs found by extending the exhaustive sweep to child Gram determinant 300,000. Its largest first witness in the entire census is 524.

Here a pair consists of two inequivalent positive definite integral ternary lattices obtained from opposite secants of one parent. The realization criterion gives refined Humbert forms of genus-two Jacobians. Their geometric optimal elliptic quotient counts agree in **every** degree. The additional measurement at norm $n$ is $r_L(n)$, the number of all integer lattice vectors of that norm, counting both signs. The census counts lattice pairs. Computing these measurements for a curve given only by an equation also requires identifying its refined Humbert form.

![Frozen-panel performance on the three cohorts and first ordinary witnesses by child determinant](ordinary-discrimination.png)

## Independent validation and recalibration

The 128 original selections comprise 108 local-obstruction pairs, 13 residual pairs and seven neighbour-isometry pairs. Seven explicit changes of basis match the family presentations to reduced census rows, including six exchanges of the left and right sides. This leaves 152 previously unmeasured neighbour-isometry pairs. Their selection is determined entirely by the archive. Their transfer rate therefore measures a specific change in the mix of proof mechanisms. [Recovery, witnesses and verification](CENSUS.md) · [Pinned starting program](https://github.com/towre676-cloud/crest-root-calculus/blob/28460b9069e1c2c0391a8b3a863982a5a38b57e1/research/recovered/2026-12-07/towre676-cloud-research-audit/quotient-panel/family_test.py)

| Population | Pairs | Frozen six | Refit eight | Frozen six plus four |
|---|---:|---:|---:|---:|
| Original calibration | 128 | 128 | 128 | 128 |
| Original holdout | 152 | **89** | 152 | 152 |
| All original pairs, $D\le200{,}000$ | 280 | 217 | 280 | 280 |
| $200{,}000<D\le225{,}000$ | 32 | 15 | 27 | 28 |
| $225{,}000<D\le250{,}000$ | 30 | 17 | 27 | 29 |
| $250{,}000<D\le275{,}000$ | 30 | 19 | 22 | 30 |
| $275{,}000<D\le300{,}000$ | 41 | 20 | 30 | 34 |
| **All four new bands** | **133** | **71** | **106** | **121** |

The original holdout is independent for the **frozen six**. Both enlarged panels were selected using all 280 original pairs. Every panel was carried unchanged into the four new bands. Of the 152 held-out pairs, 53 have just one successful frozen probe, 28 have two and eight have three. The most successful individual frozen norm on the holdout is 392, which separates 28 pairs. [Frozen coefficient counts on every pair](frozen-validation.json)

With candidate indices restricted to $1\le n\le600$, the exact minimum for the original 280 is **eight**. One optimum is **161, 192, 296, 317, 329, 341, 365, 380**. If the six original indices must be retained, the exact minimum is **four additions**. One choice is **12, 281, 305, 449**. These are within-pair separation results. For the lower bound, each norm is encoded by the set of pairs it separates, and subsets of other columns may be discarded. At any uncovered row a feasible cover must use one of its incident columns. Exhaustion with this branch rule and a lower bound from rows with disjoint choices eliminates every seven-index solution on the 280 rows and every three-addition repair on the 63 misses. [Exhaustive search](panel_search.py) · [Panels and fresh-band scores](panel-search.json)

## Exact adaptive decisions

* **For a specified pair of forms**, the solver returns the first differing coefficient, both exact counts and a replayable prefix. It compares representations in the parent congruence planes with a second enumeration in integral bases of the children. A finite bound from Schiemann's theorem on ternary forms also terminates the comparison on isometric inputs. A separate modular-form bound checks the same decision problem. Within the 280 original pairs the median first norm is 12 and the maximum is 269. The new 133 have median 12 and maximum 524. Two pairs at $D=299{,}520$ reach 524, both with counts $(0,2)$.
* **For the existing infinite family**, $D=1440(1+18t)$ gives the one required measurement $n=D/720+3$. The two counts are $(0,2)$ in the family presentation. The frozen six work exactly at admissible parameters $t=0,1,2,4,5,6,7,9$. They miss every later admissible parameter.
* **For a second infinite family**, found from seven held-out misses, every differing coefficient has $n\equiv1\pmod8$. None of the frozen six belongs to that residue class. All six fail at every parameter, and the exact one-query replacement is $n=D/1152+3$. The first archived example has $D=16{,}128$ and separates at 17. A complete double enumeration at $D=276{,}496{,}128$ verifies equality through 240,016 and counts $(0,2)$ at 240,017. [Proof and exact certificates](BLIND_FAMILY.md)
* **For an unknown catalogue child with known determinant**, a tree chooses the next norm from the preceding observed count. At most three coefficient queries identify any of the original 560 classes. Across all **826** classes through determinant 300,000, at most **four** suffice. At $D=299{,}520$, a set of 26 candidate classes requires four in the worst case using norms through 600. The decision trees were fitted to the catalogue, exhaustively optimized and traversed on each candidate. [Algorithm, bounds and worked query tree](ADAPTIVE.md) · [Original trees](identification-200000.json) · [Extension trees](identification-extension.json)

For equal-determinant inequivalent ternary lattices of minimum at least four, the first ordinary discrepancy satisfies $d\le\lfloor3D/8\rfloor$, and for $D\ge800$,
$$
d\le\left\lfloor\frac{D+128}{12}\right\rfloor.
$$
Combining this upper bound with the existing unbounded family proves that the largest required ordinary prefix at determinant at most $X$ has growth $\Theta(X)$. The upper bound gives a safe stopping point for every pair in the class. The individual lattices can certify much earlier stopping points.

The determinant alone can support arbitrarily many distinct first indices. At $D=231{,}648{,}480$, for example, two pairs first differ at **281** and **321,737**. Both counts are zero for each pair at the other pair's first norm. A Chinese remainder construction gives arbitrarily many such pairs at a common determinant. Within this construction, the determinant and the gcd of the two-by-two Gram minors, after removing factors of 2, 3 and 5 from the gcd, recover the right index from any integral presentation. The obstruction concerns predicting *first* indices. A later norm may still separate more than one pair. [Proofs and replay](determinant-families.md)

## Exhaustive extension through determinant 300,000

The new bands use the same reduced integral parents, mod-four condition, parent isometry and secant orbits, local realization tests, and norm-one exclusions as the [original census](../delay/README.md). Four disjoint searches with an exclusive lower cutoff and inclusive upper cutoff exhaust the interval.

| Child determinant interval | Parent classes | Inequivalent child pairs | Eligible Jacobian pairs | Equal by neighbour isometry | Additional equal by parent Sturm | Largest first ordinary difference among equal pairs |
|---|---:|---:|---:|---:|---:|---:|
| $(200000,225000]$ | 38,004 | 97,335 | 77,822 | 19 | 13 | 305 |
| $(225000,250000]$ | 42,445 | 109,420 | 87,723 | 20 | 10 | 341 |
| $(250000,275000]$ | 46,064 | 119,685 | 95,719 | 17 | 13 | 377 |
| $(275000,300000]$ | 50,914 | 133,017 | 106,361 | 24 | 17 | 524 |
| **Extension** | **177,427** | **459,457** | **367,625** | **80** | **53** | **524** |

The extension gives **133 exact full-spectrum equalities** and **367,492** realized pairs with differing quotient spectra. The cumulative census through 300,000 now contains **413** equalities among **656,899** realized pairs. Exact unimodular isometries independently verify all 80 newly matched neighbour pairs. For the other 53 equalities, the signed parent-neighbour square coefficients vanish through the weight-two Shimura lift's Sturm bound. Degree 72 in the initial child screen only rejects cases with an actual difference. Every survivor goes to an all-degree test. [New isometry matrices](neighbour-200000-300000.json) · [New ordinary witness certificates](adaptive-extension.json)

The new square-shell counter evaluates these Sturm tests by tabulating a positive binary form. Write the diagonal of the parent-neighbour Gram as $a,b,c$, its upper off-diagonals as $u,v,w$, and put $H=ab-u^2$, $K=aw-uv$, $F=Hy^2+2Kyz+(ac-v^2)z^2$. Then
$$
 aQ=(ax+uy+vz)^2+F.
$$
For each residue $r=uy+vz\pmod a$, tabulate the exact number of binary representations at index $(F+r^2)/a$. For norm $m^2$, sum table entries at $m^2-aj^2-2jr$ over $|aj+r|\le\sqrt a\,m$. Each triple has a unique such $j$ within its residue class. Negation handles opposite classes with the same multiplicity. This computes the complete signed square coefficients used in the proof and admits an independent check with the original volume enumerator. [Binary-slice implementation](square_shells.cpp) · [Band classifier](determinant_band.py)

## Reproduce

Run from this directory in a checkout of the repository. Python 3.10 or later and the standard library suffice for the historical certificate, family proofs' finite checks, adaptive witnesses, and panel optimization.

~~~sh
python -B score_frozen.py
python -B determinant_families.py
python -B blind_family.py
python -B adaptive_receipt.py neighbour-certificates.json ../delay/local-square.json --verify adaptive-200000.json
python -B adaptive_receipt.py band-*.json --verify adaptive-extension.json
python -B identify_catalog.py adaptive-200000.json --verify identification-200000.json
python -B identify_catalog.py adaptive-extension.json --verify identification-extension.json
python -B panel_search.py band-*.json --verify panel-search.json
python -B check_band_neighbours.py band-*.json
~~~

A C++17 compiler, NumPy and cypari2 with PARI are required to regenerate the exhaustive search. Each command below rebuilds and checks an entire band. Add `--reference-shells` to use the original three-dimensional square-shell enumerator for the Sturm step. The figure can be regenerated with Matplotlib and `python figure.py`.

~~~sh
python -B determinant_band.py 200000 225000 --verify band-225000.json
python -B determinant_band.py 225000 250000 --verify band-250000.json
python -B determinant_band.py 250000 275000 --verify band-275000.json
python -B determinant_band.py 275000 300000 --verify band-300000.json
~~~
