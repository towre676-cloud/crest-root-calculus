# Six ordinary theta coefficients distinguish 128 pairs of ternary lattices

A single recalibrated panel at norms **77, 269, 341, 392, 444, 540** separates the two members of each of 128 specified equal-quotient-spectrum pairs. Each norm separates 14, 32, 31, 59, 28 and 36 pairs respectively. Six is the exact minimum over ordinary norm indices from 1 through 600. The original computation on 122 pairs provides the lower bound. The enlarged computation supplies a six-index witness for all 128. The other 152 of the 280 census pairs remain outside this test.

The calculation proceeded in two stages. An initial optimal panel was fixed on 122 pairs. We then constructed all six further in-range admissible examples of the published family other than its already included t=0 case. Their parameters are t=1,2,4,5,6,7. The original panel separated only t=5 and 7. All six first differences match the independently derived formula 5+36t. Reselecting six bounds after observing these failures yields the 128-pair panel above. Its fit to the six additional pairs is a recalibration result.

For each of 122 pairs known in the published Crest–Root census to have identical geometric elliptic quotient counts at every degree, count all signed integer vectors of norm 108, 189, 252, 309, 392 and 557 in the actual two child lattices. At least one count differs within every pair. Each index separates 25, 44, 34, 45, 59 and 56 pairs, respectively. For the determinant-1440 example norm 5 already gives 0 versus 2. The largest first differing norm among these 122 pairs is 236.

Six is the smallest possible number of individual ordinary norm coefficients from 1 through 600 that covers these 122 specified pairs. Other six-element panels can work. The included proof computes each count exactly in two integral presentations, removes dominated search columns and exhausts all choices of at most five coefficients by branching on a pair still requiring separation. Among 132 undominated columns the lower-bound search visits 14,940 distinct states.

The finite claim compares the two members of each listed pair. Identifying an arbitrary member among the entire collection would require a bigger comparison problem. Candidate norms above 600 lie outside the minimum-cardinality calculation. These additional observations are ordinary lattice coefficients. Their acquisition from curve equations depends on a verified construction of the associated forms. The upstream family in the census paper has first ordinary difference at norm 5+36t, which gives an obstruction to any universally fixed finite panel.

## Reproduce

Run `python replay.py` with Python 3.10 or later for the initial 122 pairs, then `python family_test.py` for the six additional cases and the recalibrated 128-pair calculation. Both programs accept `--output fresh.json` to produce a new receipt. Only the standard library is required. The receipts supply the parent matrix entries, two secants and side-by-side counts at each selected norm for every pair.

Each parent is stored as determinant, a, b, c, u, v, w, with diagonal a,b,c and upper off-diagonal u,v,w. A child consists of the parent vectors whose reductions modulo 3 lie in a selected secant plane. The first computation enumerates the parent and tests plane membership. The second constructs a determinant-three integral basis for the child and enumerates the restricted Gram form. In both, the positive definite Gram matrix bounds each coordinate by its diagonal entry in the inverse Gram matrix times the norm cap, after squaring.

## Inputs

The 121 explicitly identified local and residual cases (108 local, 13 residual) come from the first file. The second supplies the additional smallest neighbour-isometry case and aggregate census coverage. The replay checks both upstream Git blob IDs. The equality of elliptic quotient counts in all degrees is an upstream result. This calculation independently checks equality of ordinary theta coefficients at square indices through 600, and computes the extra information at nonsquare indices.

- [local-square.json at the pinned revision](https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/elliptic-quotients/opposite-secant-spectra/delay/local-square.json)
- [census-200000.json at the pinned revision](https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/elliptic-quotients/opposite-secant-spectra/delay/census-200000.json)
- [Census script and secant conventions](https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/elliptic-quotients/opposite-secant-spectra/delay/census.py)
- [Census, coverage and infinite family proof](https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/elliptic-quotients/opposite-secant-spectra/delay/README.md)
