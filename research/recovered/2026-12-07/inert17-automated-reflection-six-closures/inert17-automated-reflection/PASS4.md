# Inert-17 IV: closure by two rank-one quotients at 83

## Result

Let K=Q(sqrt(2)), and let C be the smooth complete curve with affine equation

    y^2 = 5880 x^5 + 11501 x^4 + 8630 x^3 + 3113 x^2 + 540 x + 36.

**Theorem.** C(K) consists of exactly 24 points. The six nonrational abscissae are

    (-20 +/- 2 sqrt(2))/49, (-1 +/- 2 sqrt(2))/7, (-3 +/- sqrt(2))/14.

Each has two ordinates. The rational-abscissa points are the six rational branch points (including infinity) and the six points above x=-1/2,-1/3,0. The full exact point list is in `five_completed_rows.json` (seed 33, quadratic field). The same number of points persists over L=Q(sqrt(2),sqrt(-3)). This closes exactly five previously open original census rows: seeds 33 and 62 over K, and seeds 33,46,62 over L. The source census at commit `4994880b5018e58feae2cc3454df71eb13b57557` had 991 complete of 1248, and identifies these five open rows with quadratic target `[3,2,1]`. The new mathematically certified count is 996/1248, 252 remaining. This package does not mutate the upstream repository or public site. The previous pass documents retain their historical status statements; this note supersedes those statements for this target.

The proof is computer-assisted with exact integer/rational arithmetic and the analytic sigma/height identities in `PROOF.md`, `PASS3.md`, and the original Inert-17 proof. It is not a proof-assistant certificate. In this pass both rational twists were re-proved independently, so the previous rational-catalogue completeness dependency is no longer necessary.

## 1. Input reduction and replay

Use v=3+1/x, w=(v-3)^3 y, with the six forms

    (v-3), (v+2), (3v-1), (2v-3), (2v+1), (3v-2).

Their homogeneous product F gives w^2=F(v). There are six distinct rational branch points. The transformations v->1-v and v->1/(1-v), with the lifts of PASS3, generate the order-six action on abscissae. The local squareclass covering over K uses the seven generators of S-unit squareclasses specified in PASS3. Replaying the covering and trace scripts yields 15 paths; six are excluded for nonbranch points by rank-zero four-form covers with torsion four, three have incompatible trace constraints for nonrational abscissae, and six force conjugation to agree with a reflection. The three reflections are conjugate. It is enough to take conjugate(v)=1-v, with v=(1+t sqrt(2))/2 and t rational nonzero.

The two possible paths on this line are conjugate. Put A=25-2t^2, B=18t^2-1, C0=4-2t^2. The sextic is ABC0/16. The path norms imply A/B is seven times a square and C0/B is a square. Hence all three quantities are positive: all negative is impossible since B<0 would imply A>0. ABC0 is a square or twice a square in Q. The resulting two systems are

    A=u^2, B=7r^2, C0=7z^2;
    A=2u^2, B=14r^2, C0=14z^2.

The first system is impossible at 5, on clearing the coprime denominator n of t=m/n: the first equation modulo 5 forces 5|m, and the second then forces a square to be 2n^2 mod 5. In the second system use the equivalent equations

    u^2=25/2-t^2, r^2=(18t^2-1)/14, z^2=(2-t^2)/7.       (1)

The exact point t=1/2 has u=7/2, r=z=1/2; both signs of w give the verified nonrational orbit.

The original elliptic quotient has roots (-8,27,216). Its rank-one rational characters c=1,2 are certified by exact rational two-descent and non-torsion points (272,1960), (474,2940) on the respective cubics. Their formal log bases and norm heights are recomputed in `replay_all.sh`. The four bad rational primes are 2,3,5,7. Fast content arithmetic verifies all local upper sets and smoothness of the multiplied elliptic projections. On the reflection line the path-conditioned contents give the exact unique norm-log RHS `(576 log_11(2),576 log_11(2))`. With the Taylor and derivative bounds in PROOF, the entire surviving rational-parameter set is contained in the four discs

    t mod 121: 16, 60, 61, 105.

The first scalar height map has unit derivative on each disc. The discs 60,61 contain t=-1/2,+1/2 respectively and no other solution. The terminal exclusion below handles 16,105. This is an arbitrary-depth upper bound, not a denominator search.

## 2. Five rank-one elliptic quotients of the reflection system

Set q=t^2. Four expressions q,25/2-q,(18q-1)/14,(2-q)/7 must be squares. Each triple product is elliptic after rescaling, and so is the product of all four after inversion of q. `mw_sieve.py` proves the model identities and rank upper bounds one, and verifies a non-torsion witness in each by its Kummer class modulo the torsion classes. The two required here are

    E_A: Y^2=X(X-56)(X-350), X_A=28t^2, Y_A=392 t u z,
    E_B: Y^2=X(X+2)(X+72), X_B=-36t^2, Y_B=504 t r z.

The rational points P_A=(7,343), P_B=(-9,63) come from t=1/2. Each 2-Selmer upper set has exactly eight classes. The displayed points have Kummer classes (7,-1,-7) and (7,-7,-1) in increasing root order, not in the torsion images. Reduction orders for E_A at 11,13,17 are 8,16,20 with gcd four; for E_B at 11,13 they are 16,12 with gcd four. Good odd degree-one reduction injects torsion; both curves have full rational two-torsion. Thus both have torsion of order four and rank exactly one.

For a rank-one curve write P=kG+T for a generator G modulo torsion. Let h=#E(F_11). If v_11 of the formal parameter of [h]P is exactly one, then 11 does not divide k: otherwise [h]G is formal and its multiple by 11 has valuation at least two. Hence for every R=nG+S the ratio lambda=n/k is 11-integral. Its residue can be computed from the first formal parameter digit of [h]R divided by that of [h]P, using linearity modulo 11^2 of the formal logarithm. The possible sign of Y replaces lambda by -lambda; write |lambda|_11=min(a,11-a) for a in 0,...,10.

`verify83.py` computes the formal digits by exact Jacobian-coordinate multiplication modulo 121, and cross-checks the basis digits by rational group multiplication. For t=16 mod 121 we get

| curve | h | X mod 121 | Y mod 121 (one sign) | digit of [h]R | digit of [h]P | abs(lambda) |
|---|---:|---:|---:|---:|---:|---:|
| E_A | 8 | 29 | 53 | 9 | 9 | 1 |
| E_B | 16 | 101 | 36 | 0 | 1 | 0 |

The negative disc 105 gives the same absolute classes. The known discs 60 and 61 give (1,1). Nonzero basis digits also prove the required 11-saturation; neither full generator identification nor an assumption about index is needed.

## 3. The decisive auxiliary prime 83

Both curves have good reduction at 83 with exactly 88 points. Multiplying by eight projects to the order-eleven subgroup. The points [8]P_A=(59,6) and [8]P_B=(27,59) both have exact order 11. Since the coefficient k above is prime to 11, [8]R = [lambda mod 11] [8]P on this finite subgroup. A rational solution of (1) must reduce to an admissible projective parameter over F_83: check that all four homogenized square expressions are squares, allowing zeros, including the possible denominator-zero reduction. Exactly ten finite residues pass, and infinity does not. The complete table, up to simultaneous +/-t pairs, is

| t mod 83 | abs(lambda_A) | abs(lambda_B) |
|---|---:|---:|
| +/-10 | 1 | 5 |
| +/-21 | 4 | 0 |
| +/-22 | 5 | 3 |
| +/-33 | 2 | 4 |
| +/-41 | 1 | 1 |

These values are obtained by enumerating 11 multiples of each [8]P and comparing the reduction of [8]R computed from X(t) and either sign of Y. Neither sign choice changes the absolute classes. No row permits (1,0). This excludes the two previously open discs at once. The known solution has the expected reduction +/-41 at 83 and (1,1). The nonrational completeness result is therefore unconditional within the stated exact computer-assisted proof framework.

## 4. Independent rational-abscissa closure

If v is rational, F(v) is a rational square or twice a rational square; equivalently the rational twist of scale 1 or 2 has a rational ordinate. Branch points are handled separately. Over Q, the squareclass support of the six-form ratios lies in {-1,2,3,5,7}, by the pairwise determinants and primitivity of the homogeneous coordinates. `rational_cover_check.py` uses both primitive projective charts at each prime through 47, including all dyadic unit classes and real signs. It obtains nine paths for scale 1 and six for scale 2. Exact rank-zero four-form cover witnesses with torsion four exclude six paths for each scale. A nonbranch point on such a cover would map to a non-torsion elliptic point or a torsion point outside the four branch images; this is impossible. The quartic-to-cubic transformation is the same as in PASS3 and the repository, and v=infinity maps to X=0 (not a cubic branch root), so it is not omitted.

The three remaining scale-1 paths are realized by (v:1)=(0:1),(1:1),(1:0); no other rational-abscissa path remains. In `rational_height.py`, the path-conditioned local contents and two-dimensional norm-log upper sets are recomputed on the rational parameter line for each path. In each case the local residue set at 11 has just one chart and centre, no branch residue, and each of the four refinements modulo 11^2 through 11^5 retains exactly that centre. Each path has a unique exact RHS, and the finite difference with step 11^2 has a unit component. The analytic estimate of PROOF implies the corresponding scalar function is injective on that disc, at every depth. Therefore these three known centres are the only nonbranch rational abscissae. They give six points, and the six branch points give a further six. This proof is independent of the earlier rational catalogue. The nonrational orbit gives twelve more, for exactly 24.

## 5. Biquadratic transfer and five original rows

The two projections to E with roots (-8,27,216) have independent differentials: the first is proportional to (1-2v)dv/w, the second to (1+v)dv/w. Thus J(C) is isogenous over Q to E^2. Over L=Q(sqrt(2),sqrt(-3)), the character rank bounds for the twists by 1,2,-3,-6 are 1,1,0,0 respectively; the first two attain one. The subgroup Gal(L/K) acts trivially on J(L) tensored with Q. Completely split good primes 31 and 73 have elliptic orders 40 and 76, and Jacobian orders 1600 and 5776, with gcd 16. The six rational branch points give full two-torsion of order 16. Therefore all Jacobian torsion is rational two-torsion.

With the rational point at infinity as embedding origin, for sigma in Gal(L/K) and P in C(L), the class [sigma P-P] is torsion, so 2 sigma P is linearly equivalent to 2P. If the two effective degree-two divisors are distinct, their pencil is the unique genus-two hyperelliptic pencil. Both points would then be branch points, which are rational. Consequently sigma P=P and C(L)=C(K).

The census quartic polynomial is T^4+2T^2+25. It represents L via T=sqrt(2)+sqrt(-3), since sqrt(2)=(3T-T^3)/10 and sqrt(-3)=(7T+T^3)/10. Seed 33 is the base equation, seed 62 multiplies its RHS by 2, and seed 46 multiplies it by -3. The requisite square roots are in the listed fields. The five source rows are exactly those tagged `[3,2,1]` in the pinned census. `census_transfer.py` verifies all character rank bounds, torsion reduction counts, the field-coordinate identities, and every one of the 115 affine point records on its original equation using exact polynomial reduction; the five points at infinity account for 120 projective records. The common rational integer clearing all finite abscissa coefficients is 5880 for each row in the source field's power basis. The complete transferred point lists are stored in `five_completed_rows.json`.

## 6. Reuse: cross-prime rank-one sieve

More generally, a parameter curve mapping to several rank-one rational elliptic curves admits a synchronized primary-coordinate sieve. At a prime ell, use a known point primitive in the ell-primary quotient, certified by a first nonzero formal-log digit or a suitable finite reduction. For any good prime q with ell-primary group order, project the reduced elliptic point to that primary component. If the primary group is cyclic of order ell and the chosen point generates it, discrete logs give the same global coefficient residue determined at ell. Enumerating joint admissible reductions of the original parameter, not independent reductions of each quotient, can exclude combinations that each separate projection permits. This is the specific improvement that resolves the final discs here. It does not assert general termination. The other 26 unfinished normalized quadratic targets at the original checkpoint still require their own witnesses or bounds.

## Replay and scope

Run `bash replay_all.sh` with Python 3.10+ and assertions enabled. No PARI, Sage, network, or external packages are required for these computational certificates. The underlying analytic and algebraic proof arguments are supplied in these Markdown documents. `python verify83.py` is the short final-disc certificate, `python rational_height.py` is the independent rational-abscissa certificate, and `python census_transfer.py` produces the original-field point lists. The original target register is included as a historical input. For the full original census, follow the pinned source link in `five_completed_rows.json`; the archive contains the extracted row mapping, not the entire census. The prior passes are included as proof dependencies, and the replay regenerates the relevant computations. No general effective Mordell conjecture, formal verification, or repository/site update is claimed.
