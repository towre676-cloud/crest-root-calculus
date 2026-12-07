# A height bound from three conjugate projections

The current census combines the 991-list register below, 18 recovered completions, and 22 further lists. It reaches **1,031 of 1,248**, with 12 two-character rows among the 217 still open. [Fixed-locus theorem, exact point lists, and replay](fixed-locus/README.md).

The December 3 register contains 96 smooth genus-two equations over 13 specified fields, giving 1,248 distinct curve–field pairs. It determines 991 full projective point lists, including every one of the 365 previously open inputs for which the orbit elliptic curve has a certified rank upper bound of one. All 96 rational curves are complete. Seed 8 has 24 points by paired quadratic Chabauty, using the supplied Sage output. Seed 103 has 12 by a new 11-adic numerator argument. The independent replay and trust assumptions are in [the two seed proofs](SEEDS.md). All counts include the unique point at infinity in the input quintic model.

| Base field | Equations tested | Full lists | Open |
|---|---:|---:|---:|
| Rational | 96 | 96 | 0 |
| Eight quadratic fields | 768 | 732 | 36 |
| Four biquadratic fields | 384 | 163 | 221 |

## Descent with several active characters

[Two fixed points and four complete lists](quadratic/INERT17.md) proves the four additional inert-17 cases. Run `python research/field-descent/quadratic/proof17.py` to recompute the entire extra stage. This includes all local partitions, ranks, heights, and the biquadratic transfer.

[Six square classes, one elliptic curve](quadratic/README.md) gives an elementary Gaussian proof for seeds 62 and 436, the 409 new curve–field lists, the full three-character cases, and the exact scope of the double-oloid experiment. The field census reads the compressed target summaries. Run both audit commands in that chapter to regenerate their mathematical witnesses, then run transfer.py to check the original equations and field reductions.

## The rank-one height inequality

Let the six branch values in the coordinate v be the anharmonic orbit of the integer s, where 3 ≤ s ≤ 18. The input chart is x=1/(v−s). The code verifies the sextic identity after setting w=(v−s)³y. Its leading coefficient is the constant coefficient f(0) of the input quintic. With u=v(1−v), the quotient E has equation w²=D∏(u−u_j), where D=−f(0) and the three u_j are the distinct branch images.

The order-three automorphism ρ sends (v,w) to (1/(1−v),−w/(1−v)³). On regular differentials dv/w and v dv/w it sends the first to (v−1)dv/w and the second to −dv/w. Its action thus satisfies 1+ρ+ρ²=0 on the Jacobian, by faithfulness of the differential in characteristic zero. If φ(v,w)=(u,w), the three points Q_i=φ(ρⁱP) have a constant sum on E. Evaluating at a branch point shows the sum is torsion. The formula extends over the poles on the smooth projective models.

Write h for absolute logarithmic Weil height and ĥ for the Néron–Tate height. For a homogeneous degree-d map F=[A:B] with primitive integral coefficients and nonzero resultant, the code computes an integer H_F satisfying |h(F(P))−d h(P)| ≤ log H_F in every number field. For the upper bound take the larger coefficient L¹ norm. For the lower bound invert the Sylvester matrix and clear a single denominator M in the two identities expressing M X^(2d−1) and M Z^(2d−1) as multiples of A and B with polynomial coefficients of degree d−1. Take the larger sum of absolute coefficients in these identities. The product formula cancels M. The proof applies at nonarchimedean places by the ultrametric inequality and at archimedean places by the triangle inequality.

Apply this construction first to the three degree-two maps u∘ρⁱ on the v-line, with common factor H₂=4. Apply it next to duplication on the u-line of the monic cubic B=∏(u−u_j). Its numerator is B′²−4B(b+2u) and its denominator is 4B, where b is the quadratic coefficient. Twisting the curve leaves this rational duplication map unchanged. Telescoping the duplication inequality gives |2ĥ(Q_i)−h(u_i)| ≤ (log H₄)/3. Thus |2ĥ(Q_i)−2h(v)| ≤ c, where c=log H₂+(log H₄)/3.

In rank at most one the three points modulo torsion lie on a line and sum to zero. The largest absolute coordinate is the sum of the other two absolute coordinates. Consequently the largest canonical height is at least four times the smallest. Substitution gives h(v) ≤ 5c/6, including the case where the smallest height vanishes. Equivalently,

    H(v)^18 ≤ H₂^15 H₄^5,       H(x) ≤ (s+1) H(v).

The rank bound comes from rational two-descent on E and its quadratic-character twists. For a multiquadratic extension these rational character spaces exhaust E(K)⊗Q. The code tests the actual orbit quotient. Its bound is an absolute multiplicative abscissa height, including the denominators at every finite place.

## Rational covering collection

For input y²=f(x), write L for the leading coefficient and α_i for the five rational branch roots. X=Lx and Y=L²y give Y²=∏(X−Lα_i). Translate by the smallest integral branch root and divide by the common difference scale m. This yields v₀²=d∏(t−b_i), where d is the squarefree part of m, multiplied by the requested quadratic twist up to squares. Roots and infinity are recorded separately.

For every other rational point write t−b_i=d_i z_i². Each signed squarefree d_i is supported on 2, the prime divisors of d and the pairwise branch differences. Indeed an integral t can be close to at most one branch modulo a prime of good separation. At negative valuation all five factors have the same valuation. In both cases the product equation forces even parity outside that support. The real intervals give the possible signs. At a bad prime the local solver subdivides integral residue discs until at most one factor has unfixed square class. The product fixes that last class. For nonintegral t at odd primes, or valuation at most −3 at 2, all five local classes agree. The two remaining 2-adic denominator valuations are checked modulo eight. Additional good primes through 97 impose necessary local conditions. A surviving tuple need not lift to a rational point. The enumeration keeps all of them.

Any three factors give a map to Y²=h∏(t−b_i) with h the squarefree part of their class product. Four give a quartic, converted to a cubic using z=1/(t−b_l) at a branch root. On a rank-zero target all rational points are torsion. The solver enumerates the torsion, inverts the coordinate transformation and tests the original equation exactly. The fifteen subsets exhaust the choices tried by this stage. A negative root number is used only to skip a prospective rank-zero witness. Each accepted witness has a computed rank upper bound of zero.

For the remaining rational rank-one classes set v=a/b in primitive coordinates with b positive. Each branch form ℓ_i=q_i a−p_i b has a prescribed square class relative to ℓ₅=a−sb. For two distinct forms, gcd(ℓ_i,ℓ_j) divides their determinant, so only primes dividing that determinant or the prescribed relative class can enter the squarefree part of ℓ_i. Enumerate both signs and all such squarefree parts. Write ℓ_i=w_i n_i². From the height bound, |n_i|² ≤ (|p_i|+|q_i|)H(v)/|w_i|. The two smallest ranges determine a and b by two linear equations. Integral primitive pairs must pass all six square tests and the source equation. Branch zeros and v=∞ are handled separately. This is a finite calculation with a derived cutoff.

## Descent to a rational twist

At each rational reciprocal center, the maps to E₊ and E₋ have the same first coordinate U=L(z+k/z), with z=x−r and q²=k. Their second coordinates are L y(z±q)/z². The two pulled-back differentials are proportional to (z∓q)dz/y. They are independent, so the product induces an isogeny from the genus-two Jacobian J to E₊×E₋. Pullback followed by pushforward on each elliptic factor is multiplication by two, and the cross terms vanish under the reciprocal involution. The isogeny kernel is killed by two.

If all positive-rank contributions of both elliptic quotients lie in a single character χ of Gal(K/Q), then σP−χP is torsion after embedding C in J at the rational point at infinity. Here −P denotes the hyperelliptic involution on the embedded curve. When the torsion of J(K) has order 16, it equals the rational two-torsion. The order bound is obtained at split good odd primes by taking gcds of #E₊(F_p)#E₋(F_p). Full torsion injects at these unramified degree-one places, since the formal group over p Z_p is torsion-free for odd p. Now 2P′∼2P with P′≠P forces both points to be branch points by uniqueness of the degree-two pencil. Thus every nonbranch point has rational x and y is in the χ eigenspace. Writing χ as the squarefree radicand η, enumerate the rational twist Y²=η f(x), and recover all ordinates in K by exact factorization.

If the reduction bound exceeds 16, compute the torsion on each elliptic quotient over K directly. When both torsion differences vanish, the isogeny kernel argument again applies. Otherwise enumerate every pair of torsion abscissae, with identity allowed in either factor. On Y²=B(U)=U³+A U²+⋯ the relation for translation by a finite torsion point (t,w) and projected conjugate abscissa V is

    (((U−t)²(V+A+U+t)−B(U)−B(t))²−4B(t)B(U))/(U−t)² = 0.

The identity relation is V−U=0. The polynomial follows by eliminating the sign in the chord law and extends across U=t by the projective group law. Eliminate V between the two actual cubic relations. Every nonidentity pair in this census has nonzero resultant, verified individually. Enumerate all K-roots, then all source fibres and ordinates. Infinite U occurs only at rational branch abscissae. This procedure includes exceptional points without presupposing that all torsion is rational.

## Replay and scope

Install Python 3, PARI/GP with cypari2, NumPy and SymPy. Unpack the download with the research directories as siblings, or use the research directory of the GitHub checkout.

    python research/parallel-perspectivity/exhaust.py
    python research/field-descent/replay.py --workers 4

The first command regenerates the recorded quotient identities, ranks and bounded input checks and requires Node.js. It can be skipped when using the supplied full-menu files. The second regenerates 244 rational covering records and the 1,248-row census. Each completed row supplies its point coordinates in the field power basis, a common denominator, and an upper bound for absolute multiplicative height. The common denominator can exceed the maximum individual height. Field polynomial coefficients are in ascending order. Infinity is counted separately.

For seed 0 over Q, s=17, H₄=5,689,160,848,735,961,152,374 and H(v)≤3,505,788. The remaining three square classes give 36,136,610 candidate pairs before divisibility and square tests. On the quintic there are five finite branch points, six finite nonbranch points and infinity. The nonbranch abscissae are 0, −1/16 and −1/17. The exact maximum abscissa height is 288.

The 257 open rows have multiple active characters. The 244 preliminary covering records preserve their original unresolved tuples. The final census applies seed_closure.py to the four outstanding rational records. Run verify_transfers.py to check the 13 affected rows and their height bounds. Extending these conclusions to arbitrary curves requires an effective way of obtaining a suitable bounded arithmetic image from the input curve and field.

## A certificate outside the seeded family

The coefficient-level checker accepts any smooth rational sextic in the supplied coordinate, verifies F(v)=(1−v)⁶F(1/(1−v)) and finds the cubic B with F(v)=B(v(1−v)). The argument above uses these identities. A branch point over the algebraic closure suffices to evaluate the torsion constant. Rational splitting of the sextic is unnecessary. The rank engine covers Q and multiquadratic fields with the required rank bound. Whenever it produces a height bound H, the optional enumerator exhausts the field by primitive minimal polynomials. For degree e dividing [K:Q], Mahler measure is at most H^e, so the absolute value of coefficient i is at most binom(e,i)H^e. Enumerating this finite superset, taking all K-roots and checking the original sextic recovers every affine point. At infinity the two branches are defined over K precisely when the leading coefficient is a square in K. This enumeration can become expensive.

For the irreducible sextic F(v)=(1−u)³+u² with u=v(1−v), the quotient has rational rank one and H₄=1683. The derived bound is H(v)≤25. Exhaustion gives (0,±1), (1,±1) and the two rational points at infinity. The six-point example is additional to the 1,248-pair census. Run it directly from the equation.

    python research/field-descent/certify_sextic.py --sextic '[1,-3,7,-9,7,-3,1]' --enumerate
    python research/field-descent/verify.py

The verification script also checks every reported affine fibre, recovers all earlier rank-zero lists, and performs an independent PARI search through rational orbit height 256 on all 240 completed rational covering records.
