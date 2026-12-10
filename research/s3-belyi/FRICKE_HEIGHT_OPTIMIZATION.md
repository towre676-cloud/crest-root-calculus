# Optimal Fricke chart for explicit genus-two height and twist certificates

**Crest–Root / December 10, 2026 · exact algebra and independent replay**

## Statement and scope

For a nondegenerate rational branch parameter

\[
q\in\mathbb Q\setminus\{0,\pm1,\pm3\},\qquad
q^*=\frac{3(q+1)}{q-3},
\]

consider the rational \(S_3\)-symmetric genus-two sextic

\[
C_{q,m,A}:\quad y^2=A\prod_{r\in\{mq,m(q+3)/(q-1),m(q-3)/(q+1)\}}(z^2-r^2).
\]

The exact Fricke involution is

\[
 z'=\frac{3m^2}{z},\qquad
 y'=\frac{27m^6y}{(r_1r_2r_3)z^3},\qquad
 C_{q,m,A}\simeq_{\mathbb Q}C_{q^*,m,-A}.
\]

After rationally rescaling \(z',y'\) by degrees 1 and 3 respectively, the target can be placed in its own least-integral-root normalization \(m^*\). That rescaling leaves the squarefree twist parameter exactly \(-A\). These isomorphisms preserve rational-point completeness and the Jacobian Mordell–Weil rank. Since each Jacobian has rank twice that of its marked elliptic quotient, the *rank-at-most-one hypothesis* is inherited by both charts.

Let \(B(q)\) denote the independently certified integer height stopping bound for \(w=z/m\). For each curve one can now **choose a search chart** with the smaller of the two bounds

\[
\boxed{B_{\mathrm{search}}(q)=\min\{B(q),B(q^*)\}.}
\]

**Important:** this formula bounds the normalized abscissa *in whichever chart is selected*. It does **not** mean the original coordinate \(w\) necessarily has height bounded by \(\min\{B(q),B(q^*)\}\): the actual transformation of the normalized coordinate is \(w'=3/w\), which changes projective height. The Fricke chart is used because it represents the **same rational points** with a potentially smaller height bound.

For squarefree integral \(A\), the same choice is available for the sufficient all-height **twist cutoff**. For the integer-normalized branch roots \(r_i(q)\) and scale \(m(q)\), define

\[
T(q)=B(q)^6\prod_{i=1}^3
\max\{r_i(q)^2,\lvert m(q)^2-r_i(q)^2\rvert\}.
\]

If the elliptic rank is at most one and \(\lvert A\rvert>\min\{T(q),T(q^*)\}\), the genus-two curve has exactly its six rational Weierstrass points. The argument is the same direct divisibility contradiction \(\lvert A\rvert\mid\lvert N(a,b)\rvert\le T\) in the selected chart; the sign swap \(A\mapsto-A\) does not change the absolute cutoff. This does **not** impose or prove a numerical rank bound.

## Exact finite certificate on 97 integral branches

For every integer \(q=4,\ldots,100\), the source recomputes the exact 8-by-8 integral Sylvester matrix of the elliptic duplication map for both \(q\) and \(q^*\). It constructs the two integer degree-three Bézout pairs from the fraction-free inverse of that matrix, then verifies

\[
U_0F+V_0G=M,\qquad U_7F+V_7G=Mw^7,
\]

coefficient-by-coefficient, with \(M>0\) and a common denominator. The independent standard-library checker rederives **all 194 primitive quartic coefficient pairs**, tests **388 exact degree-seven polynomial identities**, and confirms the complete exact 18th-root bounds. No floating-point value enters these proofs. The integer matrix inversion makes the full 194-check generation complete in **2.37 seconds** on this particular runner (the previous full-adjugate minor calculation exceeded 200 seconds). This is a one-host implementation measurement, not a general asymptotic speed ratio.

Out of 97 branches, **32 admit a strictly smaller height bound in the Fricke chart**. The same 32 branches admit a smaller sufficient twist cutoff.

| Integral \(q\) | Fricke \(q^*\) | Original \(B(q)\) | Fricke \(B(q^*)\) | Denominator reduction | Sufficient twist-cutoff reduction |
|---:|---:|---:|---:|---:|---:|
| 6 | 7 | 2,790,562 | 111,662 | 25.0x | 8.95 × 10¹²x |
| 12 | 13/3 | 75,096,669 | 2,142,423 | 35.1x | 5.56 × 10¹¹x |
| 24 | 25/7 | 2,291,185,202 | 45,181,647 | 50.7x | 2.56 × 10¹¹x |
| 48 | 49/15 | 72,423,674,545 | 975,885,208 | 74.2x | 1.52 × 10¹¹x |
| 96 | 97/31 | 2,310,403,996,302 | 31,165,877,878 | 74.1x | 9.37 × 10⁹x |

The reduction factors are quoted for readability. The CSVs and JSONs contain **exact integers** for both bounds and every branch; `verify_fricke_optimal_cutoff.py` recovers the integer-root scale and the product of endpoint bounds independently.

The case \(q=4\) does *not* benefit from switching to \(q^*=15\): its original bound \(638,822\) is lower than the partner bound \(2,205,360\). This confirms the coordinate choice used in the full \(q=4\) finite sieve.

## Reproducibility and dependencies

The generic fraction-free calculation imports `height_oracle.py` from the preceding PR #52 and uses SymPy 1.14. The independent verifier and cutoff verifier use only Python's standard library.

```bash
python research/s3-belyi/verify_fricke_height_fast.py
python research/s3-belyi/verify_fricke_height_independent.py \
  research/s3-belyi/fricke_height_4_100.json \
  research/s3-density-height/rankone_height_summary.csv
python research/s3-belyi/fricke_optimal_twist_cutoff.py
python research/s3-belyi/verify_fricke_optimal_cutoff.py
```

The source and certificate tables are review-only research additions. They rely on the prior globally justified rank-one stopping theorem, the explicit rational Fricke isomorphism, and the complete coefficient arithmetic above. They do not establish that all twists have rank at most one, do not resolve the 972 higher-Selmer cases, and do not give a point-list theorem for general genus-two curves outside the rational \(S_3\) family.