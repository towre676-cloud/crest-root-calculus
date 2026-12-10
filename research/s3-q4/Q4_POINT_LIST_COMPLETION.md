# Completing the q=4 and q=15 S3 twist panels at elliptic Selmer dimension three

**Crest-Root Calculus, arithmetic research note, 10 December 2026**

## Theorem (finite, computer-assisted; all rational heights)

Let
\[
C_A: y^2=A(z^2-3600)(z^2-1225)(z^2-9),
\]
where \(A\) is a signed squarefree integer with \(2\le |A|\le80\). For every one of the **54** values in `q4_rankone_cases.txt`, the inherited local 2-descent certificate has \(\dim_{\mathbf F_2}\operatorname{Sel}_2(E_A)=3\), so \(\operatorname{rank}E_A(\mathbb Q)\le1\). The separate exact duplication/Sylvester height theorem then implies
\[
H(z/15)\le \lfloor(16^{15} C_4^5)^{1/18}\rfloor=\boxed{638,822},
\qquad C_4=193645996440583530.
\]
The two exhaustive checkers in this supplement show that no rational nonbranch point occurs in this entire height region. Consequently
\[
\boxed{C_A(\mathbb Q)=\{(\pm60,0),(\pm35,0),(\pm3,0)\}}
\]
for each of the 54 indicated signed-squarefree values, with **no restriction on the height of an unobserved point**.

The exact Fricke isomorphism \(q=4\leftrightarrow q^*=15\) maps this 54-element set of twists \(A\) to the twists \(-A\) of the q=15 family with branch roots \((420,36,21)\). The q=15 Selmer table independently confirms \(\dim\mathrm{Sel}_2=3\) for precisely those 54 mapped values. Thus the same complete six-point classification holds for **108 additional labeled equations** in the original q4..41, \(2\le |A|\le80\) census.

This result is conditional only on the *proved preceding* 2-Selmer rank bound, the global rank-one height inequality, and the exact rational Fricke/S3 automorphisms, each carrying an explicit source certificate. No height-limited point search is being presented as an all-height result without a proven stopping bound.

## Exact finite proof

Any nonbranch rational point is transported by its rational order-six S3 action into a rational point with normalized abscissa
\[
w=z/15=a/b,\qquad0<a\le b\le638822,\quad \gcd(a,b)=1.
\]
The value \(w=1/5\) is a rational branch point (\(z=3\)), so no nonbranch point has \(5a=b\). The other potential exceptional values \(z=0,\infty\) are not rational when \(A\) is a nontrivial signed squarefree integer. With
\[
N(a,b)=\prod_{r\in\{60,35,3\}}\big((15a)^2-(rb)^2\big)\in\mathbb Z,
\]
the original curve equation is \(y^2=A N/b^6\). Because \(A\) is signed squarefree, rational squareness forces \(N/A\) to be a nonnegative **integer perfect square** (equivalently \(A N\) is an integer square). The sign of \(N\) on \(0<w\le1\) is the sign of \(5a-b\). Hence the search may restrict to \(5a>b\) for positive \(A\) and \(5a<b\) for negative \(A\), without excluding any rational nonbranch points.

Both exact C++ programs test every such primitive pair. At each of the 24 good primes
\[
83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199
\]
a point necessarily satisfies the Legendre condition \(\chi_p(A N)\ge0\); zero values are retained. These filters are **necessary only**. Every surviving primitive pair undergoes an exact `boost::multiprecision::cpp_int` square-root test of \(N/A\), with no fixed-precision overflow.

The first implementation uses packed residue bitsets and a shared quadratic-character trie. The independent second implementation loops separately over all 54 twists, recomputes 24 residue intersections directly and evaluates every surviving square with its own arbitrary-precision arithmetic. Both check the same mathematically exhaustive rectangle, but their control flow and filtering architecture differ. They each produce the following complete partition:

| Denominator \(b\) | Modular pairs surviving | Primitive pairs surviving | Rational nonbranch points |
|---|---:|---:|---:|
| 1...150000 | 56768 | 34597 | 0 |
| 150001...300000 | 170940 | 103980 | 0 |
| 300001...450000 | 285272 | 173345 | 0 |
| 450001...638822 | 522292 | 317770 | 0 |
| **Total** | **1035272** | **629692** | **0** |

All four ranges cover \(1\le b\le638822\) with no overlap. The standard-library `audit_q4.py` independently reads all eight raw logs, checks the complete partition and summary counts, and reconciles the 54 twist parameters with the earlier complete rational 2-Selmer and height certificates. It rejects a missing, incomplete or discrepant log. The `q4_exhaustive_receipt.json` includes SHA-256 hashes of every source and log input.

## Expanded census status

The preceding certified signed-squarefree finite panel had **1,251** complete rational six-point lists among 3,724 labeled curve equations. Adding these 54 q=4 and 54 q=15 cases yields
\[
\boxed{1359\text{ completed labeled lists out of }3724\text{ signed-squarefree equations}.}
\]
The remaining dimension-three/Selmer-rank-at-most-one cases are \(1501-108=1393\). There remain **972** higher-Selmer cases. This counts **labeled equations**, not distinct \(\mathbb Q\)-isomorphism classes: q4 and q15 are deliberately one Fricke pair. The rank-one stopping and Fricke-optimized bound machinery offer new computational routes for the other shapes, but this note does not assert their point lists are complete.

## Replay

Use a C++17 compiler, Boost multiprecision (header `boost/multiprecision/cpp_int.hpp`), and Python 3.11+ to replay. From this directory:

```bash
g++ -O3 -std=c++17 verify_q4_rankone_sieve.cpp -o q4primary
g++ -O3 -std=c++17 verify_q4_independent.cpp -o q4ind
./q4primary 150000 q4_rankone_cases.txt 1 150000 > q4_0.log
./q4primary 300000 q4_rankone_cases.txt 150001 300000 > q4_1.log
./q4primary 450000 q4_rankone_cases.txt 300001 450000 > q4_2.log
./q4primary 638822 q4_rankone_cases.txt 450001 638822 > q4_3.log
./q4ind 150000 q4_rankone_cases.txt 1 150000 > q4_ind_0.log
./q4ind 300000 q4_rankone_cases.txt 150001 300000 > q4_ind_1.log
./q4ind 450000 q4_rankone_cases.txt 300001 450000 > q4_ind_2.log
./q4ind 638822 q4_rankone_cases.txt 450001 638822 > q4_ind_3.log
python audit_q4.py --inherited ../s3-density-height
```

(The commands are independent and may run in four disjoint parallel blocks; no hidden SAT or proprietary algebra system is needed for the finite enumeration.) Replaying the *rank* and *height* certificates uses the preceding PR #52's `scan_s3.py`, `verify_s3.py`, `height_oracle.py`, and `verify_height_oracle.py` and its `s3_census.json` / `height_oracle_4_100.json` inputs. The latter two are bundled in the distributed archive. The rank and height proofs were already hosted-green on PR #52. Publication to main is not authorized by this note; this remains a draft review proof.