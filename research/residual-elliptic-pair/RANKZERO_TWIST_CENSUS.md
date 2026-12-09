# Sixty additional complete rational-point lists in the rational S3 genus-two family

**December 9, 2026 | Exact arithmetic and finite certificates, not a universal rank theorem.**

## A frozen experiment, with all negative and positive outcomes

Fix the two rational branch triples

- shape 13: \((273,28,15)\), parameter \(q=13,m=21\);
- shape 23: \((1518,78,55)\), parameter \(q=23,m=66\).

For every **signed squarefree** integer \(A\) with \(2\le|A|\le80\), consider the smooth genus-two curve
\[
C_{A,q}:y^2=A\prod_{i=1}^3(z^2-r_i^2).
\]

The frozen search comprises **98 signed squarefree values per shape, 196 exact curve inputs in total**. The independent whole-image 2-descent gives the following **complete** census of local Selmer upper bounds:

| Shape | 2-Selmer dimension 2 (rank zero) | Dimension 3 (rank at most one) | Dimension 4 | Dimension 5 | Dimension 6 | Total |
|---|---:|---:|---:|---:|---:|---:|
| 13 | 38 | 35 | 24 | 1 | 0 | 98 |
| 23 | 22 | 46 | 26 | 3 | 1 | 98 |
| **Both** | **60** | **81** | **50** | **4** | **1** | **196** |

These are Selmer dimensions, not claims of attained Mordell–Weil ranks where the dimension exceeds two. For the **60 cases of dimension two**, full rational 2-torsion already accounts for the entire Selmer group, hence the Mordell–Weil rank is **exactly zero**.

## The complete rational-point statement

For **every one of the 60** signed squarefree twists listed below,
\[
\boxed{C_{A,q}(\mathbb Q)=\{(\pm r_1,0),(\pm r_2,0),(\pm r_3,0)\}.}
\]

| Shape | All signed squarefree A with only the six rational branch points |
|---|---|
| 13 | -2, 3, -3, 5, 6, -13, 15, 17, -17, 19, -21, -22, -23, -29, 31, 33, 34, -35, -38, -39, -41, -43, 47, -51, 53, 55, -55, -57, -61, -62, 65, -70, 71, -71, -73, 77, 78, -78 |
| 23 | -10, 13, 15, -19, 21, -21, -29, 30, -33, 38, -39, -42, -43, -47, 51, -61, 62, -65, 66, 73, -73, -78 |

The proof uses a **complete 2-Selmer calculation** for the rational elliptic quotient \(E_A:Y^2=\prod_i(X-A r_i^2)\), rather than an approximate rank computed from a special value or a point search. At every relevant odd prime \(p\), the Kummer quotient \(E(\mathbb Q_p)/2E(\mathbb Q_p)\) has four elements. At \(p=2\) it has eight. Each local image is witnessed by exact rational abscissae (with a rigorous local-square test) and checked to have full cardinality; the real image is obtained from the three ordered roots. The global Kummer classes are supported on the primes dividing \(2\prod_{i<j} A(r_i^2-r_j^2)\). Local annihilator rows in the global signed squareclass basis give 60 matrix kernels of dimension two, exactly the rational 2-torsion subspace.

For **59** of the 60 cases, direct good-prime point counts bound rational elliptic torsion by four, so
\(E_A(\mathbb Q)=\{O,(A r_i^2,0):i=1,2,3\}\). The quotient map sends a rational \((z,y)\in C_A\) to \(X=A z^2\), so its elliptic image must be one of these four torsion points. Its ordinate is finite because \(A\notin\mathbb Q^{\times2}\) (no rational genus-two infinity), while \(X=0\) is impossible since \(-A\notin\mathbb Q^{\times2}\). Hence \(z^2=r_i^2\) and \(y=0\).

### The one 3-torsion exception is still complete

For **shape 13 and \(A=-43\)**, the good-reduction order gcd is 12, not 4. The universal 3-isogeny has an actual rational point of order three at \(X=-3Am^2\): the 3-division polynomial vanishes there, and its cubic right-hand side is a nonzero rational square. Together with the rational full 2-torsion, this gives exactly twelve rational elliptic torsion points (the reduction bound excludes more). The extra elliptic abscissae have \(X/A\) in
\[
\boxed{\{-1323,2289,20349,-26607\}}.
\]
None is a rational square, so **none** can be \(z^2\). The genus-two rational-point list is again exactly six.

## Replication, including completeness of the local classes

The generation and separate audit are pure standard-library Python:

```shell
python build_rankzero_census.py
python verify_rankzero_census.py
```

The generator tests all 196 inputs, selects local witnesses only when their Kummer image strictly increases the local span, and exhausts the complete local group at every relevant prime. The independent verifier **does not search for new local points**; it checks the stored rational witnesses, local squares, local annihilator rows, signed global class supports, global linear ranks, and the finite-field torsion counts, with a separate exact 3-torsion check in the exceptional case. All 196 records, not just the positive outputs, are saved in `rankzero_census.json`. The generator and verifier both passed on this run.

**Interpretation:** These are 60 parameter-specific complete rational-point lists with exactly the same branch configuration. They are not 60 proven pairwise-nonisomorphic curves, nor do they extend the finite 1,248-row *number-field* census automatically. The remaining 136 input parameters have only Selmer upper bounds from this pass, not complete rational-point results. The next route is to combine this rank screen with the exact three-conjugate height inequality and a root-only CRT sieve, as in the three residual twists \(-85,-330,-2210\).