# Independent audit of the recovered proofs and the new extensions

Date: 2026-12-01. This audit reads the recovered sources without changing them. It does not publish to Sites or GitHub. The results below distinguish a mathematical proof review, a fresh exact computation, and arithmetic inherited from an earlier certificate.

## Verdict

No mathematical gap was found in the recovered Gaussian full-basis argument, the all-exponent Dickson classification, the stated five-level Prym endomorphism argument, the all-level shift-seven non-CM argument, the new reciprocal CM rank-two height bound, or the positive moduli example within their stated hypotheses.

The Gaussian full-basis claim has substantially more fresh verification than a checksum replay: an independent implementation recomputed its discriminant norm, j-polynomial, generator-height bounds, and every finite-group row needed to prove index one. Two arithmetic dependencies remain imported in this audit: the certified Selmer upper bound and the bad-place minimality/Tamagawa calculations. The complete fifteen-point census also uses the preceding global partition and complete local-graph calculations; the default replay checks their stored finite comparison, not their full reconstruction from the original equations.

These qualifications concern the level of fresh replay. They are not a renewed GRH assumption. The older archive contains an explicit unconditional S-class proof and programs for those inherited steps.

No result here proves termination for every arbitrary curve.

## 1. Gaussian rank and full Mordell–Weil basis

The recovered source is `reconciliation/gaussian-latest`. Its default `verify.py` was run afresh and passed file checksums, the three exact elliptic points and all eight represented classes, and the finite arithmetic comparison used in the fifteen-point census.

### 1.1 Rank lower bound and class identification

The standard-library verifier in `rank/verify_rank_three.py` works in the explicit algebra Q(i)[t]/(t^5-t+1). It checks all three point equations, their subset sums by cross-multiplied addition identities, and the cubic square-root identities identifying the archived classes. Three independent quadratic residue characters prove independence modulo two. An irreducible cubic reduction excludes rational two-torsion. These checks were freshly replayed.

The rank upper bound three is a separate inherited Selmer theorem. Combining it with the independent three classes gives rank exactly three and vanishing of the two-primary Tate–Shafarevich group. The latter follows because its two-torsion vanishes: any nonzero element of two-power order would produce a nonzero element of order two.

The source model written using y=t-i was identified exactly with the t,i model used by the standard-library verifier. This includes all three cubic coefficients, both new point coordinates, the formula for i in terms of y, and the original point G. Consequently the height and saturation calculations refer to the same points and curve as the rank proof.

### 1.2 Uniform height gap

The proof uses the relative x-coordinate canonical height

\[
H(P)=\lim_{n\to\infty}4^{-n}h_F(x(2^nP))
=2\sum_v n_v\lambda_v(P).
\]

There are five complex places, each with local weight two. Thus a complex local lower bound -0.53 contributes a total lower bound -10.6 to H. The factor two in the canonical-height convention must not be dropped.

The independent verifier recomputed

\[
|N_{F/\mathbf Q}(\Delta)|=2^{40}19^6 151^6
\]

and the degree-five minimal polynomial of j, directly by exact multiplication matrices in the degree-ten algebra. The coefficient inequality after substituting j=2000z+2000 proves |j-2000|<2000 at every embedding.

The q-series estimate and all ten rational interval bounds were separately verified. The bound on the remaining infinite-product tail is strict because |q|<1/225; its value at the endpoint 1/225 is exactly 1/14. This is consistent with the proof.

The inherited bad-place rows assert that the integral model is minimal and has Tamagawa number one at every place above 2, 19, and 151. Under those rows every local point lies in the nonsingular-reduction subgroup. The finite contribution is greater than 12.54, and hence

\[
H(P)>12.54-10.6=1.94>1.9
\]

for every nonidentity point. The standard discriminant-normalized finite and complex local-height formulas agree with this normalization. The gap also excludes nonzero torsion.

The local rows are explicitly recomputed by `basis/verify_full_basis.py`, using PARI `elllocalred`; that particular reconstruction was not rerun here because PARI/cypari2 is absent.

### 1.3 Exact generator upper bounds

The independent verifier rebuilt x(8G), x(8P2), and x(8P4) using exact field arithmetic, and computed their primitive minimal polynomials from multiplication matrices. Each minimal polynomial has degree ten. No numerical canonical-height estimate is used.

| Point | Bit length of squared coefficient norm | Fresh rational upper bound for H | Source cap |
|---|---:|---:|---:|
| G | 5351 | 122371/3840 < 31.868 | 33 |
| P2 | 7505 | 33521/768 < 43.648 | 45 |
| P4 | 5031 | 115651/3840 < 30.118 | 32 |

The integral duplication formula and the coefficient bound M<10^9 imply h_F(x(2P))≤4h_F(x(P))+500. Landau's coefficient-norm estimate then supplies the table via

\[
H(P)\le\frac{h_F(x(8P))+500/3}{64}.
\]

### 1.4 Hermite and saturation

With the rank-three input and torsion exclusion, Hermite's inequality in dimension three gives

\[
I^2<\frac{2\cdot33\cdot45\cdot32}{1.9^3}<120^2.
\]

The independent verifier counted every required finite elliptic group by summing quadratic characters, and recomputed every multiplication and discrete-log identity using its own finite-field group law. All 87 rows for the 29 odd primes from 3 through 113 passed. Each three-row matrix has nonzero determinant modulo its saturation prime. The original independent classes provide two-saturation.

The annihilation argument remains valid when the square of the saturation prime divides the finite group order: if Q=ell R, then [N/ell]Q=[N]R=0. The certificate only needs the three subgroup images to lie on the certified order-ell anchor line, as the code checks. Combining saturation with I<120 proves I=1.

Saturation through 997, also archived, is unnecessary for this index argument and was not rerun in this audit.

### 1.5 Where the unconditional Selmer input is recorded

The complete earlier chain is present inside the nested archive:

`prior/Gaussian-quintic-complete-replay.zip`

→ `inputs/Gaussian-quintic-proof-and-replays.zip`

→ `inputs/Mordell-Proofs-and-Replay.zip`

→ `prior/Gaussian-Quintic-Three-Classes-Replay.zip`.

The last archive contains `Research.md`, `w_class_certificate.py`, `w_descent.py`, and their supporting files. Sections 4–5 of `Research.md` give the mathematical argument. The degree-thirty algebra is H(i), with a degree-fifteen field H of signature (3,6). The program certifies the class number and full units of H using `bnfcertify`. A class-field argument and exact local unit tests prove that the chosen S-class group of H(i) has odd order. Independently verified squareclass characters give a full basis of its 72-dimensional S-unit group modulo squares. The descent uses those actual elements, a separately certified base field, and the imposed local conditions.

This avoids assuming a certified full degree-thirty class group. The archived `em80-unconditional-rank.log` records Selmer dimension three. This audit reviewed the S-class argument and located the executable chain, but did not rerun that number-field computation.

An older statement that all three original EM80 representatives were units is corrected by the recovered `checks/EXPLICIT-SELMER.md`: their absolute norms are 1433^2, (29·141061)^2, and 1. The first representative can be changed by an explicit square to a unit. The second has a nontrivial half-ideal class in the optional GRH class-group calculation. This correction does not affect the new rank-three proof.

## 2. Complete fifteen-point census: what was replayed

The recovered complete-census proof is separate from the later full-basis proof. Its default check verifies the saved primitive minor, every column of the finite character obstruction, the two complete stored local signature lists, and the disjointness with the permitted globally translated higher-cover signatures. It checks the fourteen affine equations and the unique point at infinity. This default replay passed.

The archived mathematical argument uses earlier unconditional global class partitions and local-graph completeness certificates to make those finite comparisons exhaustive at every height. The default check does not itself reconstruct those inputs. The `--rebuild` path provides the PARI reconstruction, and the supplied archive retains its successful earlier receipts. Publication should distinguish a fresh finite-certificate replay from a fresh end-to-end number-field reconstruction.

## 3. Curves mapping to the solved Gaussian quintic

The theorem in `general/TERMINATION.md` has the correct restricted scope. For a squarefree hyperelliptic input D of degree at least five over Q(i), every nonconstant morphism to the solved genus-two curve has the form

\[
(x,y)\longmapsto(U/V,yW/V^3),\qquad
DW^2=V(U^5-UV^4+V^5).
\]

The differential-ratio argument forces U/V to lie in K(x), and squarefreeness forces W to be a polynomial. Riemann–Hurwitz bounds the map degree by g_Y-1; the displayed degree bounds and resultant condition cover all polynomial charts. De Franchis–Severi makes each normalized map chart zero-dimensional, so exact elimination and rational-root extraction terminate. A map gives an exhaustive finite set of fibers over the fifteen target points, with poles and infinity handled separately.

A negative recognition result only certifies that no map to this particular target exists. It does not determine the source curve's rational points. The proof makes that limitation explicit.

## 4. Dickson classifications and Pryms

The fresh runs of `verify_dickson_fields.py` and `verify_dickson_pryms.py` both passed.

### 4.1 Every Dickson exponent

For C_k: w^2=(s^2-4)D_k(s), the elliptic quotient lands in E_2:y^2=x^3-4x. The supplied rational two-isogeny arguments prove rank zero over Q(zeta_8), and reduction counts at 17 and 41 plus explicit halves prove E_2(Q(zeta_8))=E_2[4]. This supplies a complete finite target list.

For k≥6, the bounds on all conjugates and integrality leave only 0, ±1, ±2, ±sqrt(2). Exact substitutions exclude ±1 and give the stated periodic table. The small-degree verifier exhausts all coefficient possibilities for k=2,3,4,5 and agrees with the table. The coefficient boxes are justified by the preceding conjugate bounds, so they are not an arbitrary search cutoff.

The general rank-zero-field statement also has a sound termination argument. Non-torsion roots Z of Z^2-TZ+1 have possible kth roots already in K(Z); S-unit coordinates leave only divisors of an explicitly computable gcd. Torsion roots have bounded degree and hence a finite list of orders, giving periodicity outside finitely many exponents. The alternative Northcott counting bound is deliberately coarse but valid. A certified rank-zero elliptic target remains essential.

### 4.2 What is proved at every Prym level

For k=3^j, the cyclotomic correspondence on the marked cubic Prym supplies real multiplication by F_k=Q(zeta_(6k)+zeta_(6k)^-1), of degree k, over that same totally real field. The differential-character calculation gives all k eigenvalues. The all-level d=6 rational point count follows separately from its rank-zero elliptic quotient.

For shift d=7, reduction at 5 has irreducible rational normalization and exactly the full genus worth of nodes. The Jacobian is semistable and completely toric after splitting the nodes. This property persists under finite extension and passes to isogeny factors. A positive-dimensional CM factor would have potentially good reduction and is therefore excluded. This proves the absence of CM factors at every level; it does not assert geometric simplicity at every level.

### 4.3 What is proved at the five certified levels

For d=6 and k=3,9,27,81,243, the two finite Frobenius certificates at each level give the full geometric endomorphism algebra F_k. The proof correctly controls every positive Frobenius power, not just the first one: one p-adic slope distinction excludes real powers; the order-three squareclass obstruction excludes proper real subfields. Thus every power has degree 2k and its centralizer is the same CM field. A second reduction with a different discriminant squareclass excludes a degree-2k geometric endomorphism algebra in characteristic zero, leaving F_k.

This proves absolute simplicity and non-CM at precisely those five certified levels. The recovered note does not extrapolate simplicity to all higher levels. The exact Galois action on the correspondence also justifies the endomorphism field of definition and the stated obstruction to a particular elementwise-compatible conjugate isogeny. It does not obstruct all possible auxiliary objects for arbitrary curves.

The degree 3^(2g) addition isogeny for a ramified cubic mark is valid: pullback on the base Jacobian is injective, since a nontrivial three-torsion kernel element would factor the degree-three map through an étale triple cover, contradicting ramification. Its dual norm has connected kernel, and the addition kernel is the graph of the base Jacobian's three-torsion. The Faltings-height transfer bound g log(3) follows from the usual two-sided isogeny inequality.

## 5. New CM rank-two height bound

The audit independently checked the critical analytic step. In the canonical-height plane, the six vectors ±T^kQ are spaced by sixty degrees, so one is within thirty degrees of P. Hence the minimum squared distance is at most A+B-sqrt(3AB). This function is separately convex in A and B. Its maximum on the height-comparison rectangle occurs at a corner, yielding exactly the two expressions in the new proof.

Combining the common lower bound for all six addition maps gives

\[
h(x)\le\max\left\{
\sqrt{c^2/4+(c+d)^2/12},
\frac{(3-\sqrt3)c+d}{2\sqrt3}
\right\}<1.711,
\quad c=\log(132)/3,\ d=\log(36).
\]

The CM source automorphism gives the exponents in u(P±T^kQ)=zeta^(2k)R_±(zeta^(2k)x) exactly. The degree-three isogeny to y^2=x^3+27 was also checked algebraically. Consequently the previously audited rank-one theorem over Q(zeta_8) supplies rank two over Q(zeta_24).

All sixteen exact checks in the new verifier passed in a temporary copy, including rational logarithm intervals, exponential ceilings, all six addition identities, the isogeny identity, and matrix-checker controls. No point count over Q(zeta_24) is asserted.

## 6. Positive moduli example and fixed-degree search

The independent replay of `certificates/moduli_certificate.py` verified the degree-twelve, 55-term plane polynomial for coefficients (7,2,5,2,9), the unique degree-one relation, and all five singular-ideal unit Gröbner bases over F_11. It additionally checked the published inverse at the rational moduli point, recovering [2:3:1].

The smoothness inference is sound: a characteristic-zero geometric singular point would specialize, by projectivity, to a geometric singular point in characteristic eleven. The degree-(2,4) complete intersection is connected and smooth, hence geometrically integral, and adjunction gives genus nine. The birational open identifies its function field with that of the irreducible plane pullback.

The polynomial relation f(q)=FG with f(e_j) nonzero excludes every cusp from the entire image closure, including limits at plane base points. For each fixed degree, the kernel and the finite avoidance argument are exhaustive. Conversely, if a fixed image closure avoids the cusps, its ideal has a form nonzero at each cusp, and raising degrees plus the finite avoidance argument supplies a certificate at some degree. This proves eventual success only for a fixed successful map; it does not prove existence of such a map for every curve.

The published theorem was checked directly in Fan–von Känel, *Rational points and rational moduli spaces*, arXiv:2501.17155v2, Section 8.1 and Corollary 8.4. The linear form belongs to the stated family because all five diagonal coefficients are nonzero. The paper defines the radical as the radical of their product, here 210, and its height is the usual logarithmic projective plane height. Thus the displayed bound 10^(10^12)·210^24 is valid for this rational plane curve. It is a theoretical finite stopping ceiling, not a completed point census or a practical search bound. The theorem has not been extended to every number field in this application.

## Reproduction and dependencies

Run these commands from the `reciprocal-pursuit` directory:

```sh
python3 -B audit/verify_recovered_gaussian.py
python3 -B audit/verify_moduli_and_cm.py
python3 -B reconciliation/gaussian-latest/verify.py
python3 -B reconciliation/descent-latest/dickson_points/verify_dickson_fields.py
python3 -B reconciliation/descent-latest/prym_heights/verify_dickson_pryms.py
```

The independent scripts use Python and SymPy; the tower and default Gaussian replays use the Python standard library. The fuller archived Gaussian reconstruction additionally requires PARI/cypari2.

Machine-readable results are `recovered-gaussian-independent-results.json` and `moduli-and-cm-audit-results.json` beside this note. The earlier reciprocal audit is in `README.md` and `verify_reciprocal_audit.py` in the same directory.

Primary reference checked for the moduli application: https://arxiv.org/html/2501.17155v2. The recovered Gaussian local-height proof cites PARI's elliptic-curve documentation and Silverman's 2024 canonical-height notes; the unconditional S-class and exact finite proofs are supplied in the recovered archive as described above.
