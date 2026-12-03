# Two fixed points and four complete lists

For seed 7 the sieve leaves five abscissae at level five. Three lift to global points. The other two keep passing the local test at every precision. An order-three symmetry forces any global point in either of their small discs to lie exactly at its centre, where the ordinate would have to square to 133³. This is impossible in the global field.

| Seed | Field | Projective points | Maximum finite x-height | Common x-denominator |
|---|---|---:|---:|---:|
| 7 | Q(√−3) | 12 | 143 | 52,492,440 |
| 169 | Q(√−3) | 12 | 143 | 52,492,440 |
| 18 | Q(√−7) | 12 | 48 | 939,120 |
| 18 | Q[T]/(T⁴+4T²+144) | 12 | 48 | 939,120 |

These four rows take the census from 987 to 991 of 1,248. The two-character remainder is 52 rows. General effective Mordell remains open.

## What was checked

This calculation follows the two-character numerator argument in the supplied Crest–Root packet. The new verifier recomputes the arithmetic from two models and four input points on elliptic curves. It reads no precomputed partitions, height values, sieve files or point lists. An analytic estimate below replaces the sampling in the submitted uniqueness argument. The verifier uses exact arithmetic and PARI routines, including elliptic rank upper bounds. This is a computer-assisted proof, without formal proof-assistant verification.

From research/field-descent/quadratic, use Python 3.11 or newer with cypari2. The two jobs can run concurrently. The reference run used cypari2 2.2.4 and PARI 2.17.2.

    python proof17.py 7
    python proof17.py 18

Running without arguments does both. Leave assertions enabled. The earlier quadratic audit intentionally replays the prior covering stage, whose target files still show these two unresolved inputs. The transfer step applies this additional theorem to exactly the four displayed rows.

## Curves and quotient

Write y²=f(x) in the original quintic chart and set v=s+1/x, w=(v−s)³y. Then w²=S(v), with S(v)=∑ fᵢ(v−s)^(6−i). The two coefficient lists in ascending order are

    s=12   −17424, −1202256, −32251427, −423576602, −2736699371, −6981494520
    s=7    1764, 68796, 1042397, 7724782, 28126601, 40382160

The first is seed 7, the second seed 18. Seed 169 multiplies the first by −3, so multiplication of y by √−3 identifies their point sets over the indicated field.

Set D=−f₀ and E given by Y²=X³+aX²+bX+c. The verifier checks the polynomial identity for the quotient (X,Y)=(Dv(1−v),Dw), as well as the symmetries 1−v and ρ(v)=1/(1−v). The lift of ρ takes w to −w/(1−v)³. The branch orbit of s under these transformations has six members. Use the three maps obtained by precomposing the quotient with 1, ρ and ρ². Their multiples by 24 are denoted Wᵢ. All maps extend to the smooth complete curves.

The test prime p=17 is inert in both fields. The curves have good reduction there. In each case E over the residue field has group invariants 24 and 12, so every Wᵢ is formal. Both rational character ranks are bounded above by one by PARI two-descent. The independent formal logarithms of U=24G and V=24H below give the matching lower bound. Thus the rank over the quadratic field is exactly two.

## Local contents at the bad places

Use a primitive pair (A,B) for v. Both rings of integers are principal with finite units. Starting with (C,D′)=(A,B), apply (C,D′)↦(D′,D′−C) for the next projection. The homogeneous coordinate of the image is

    [D C(D′−C) : D′²].

Compose the integral Kummer pairs for multiplication by 3, 2, 2 and 2 without cancelling factors. Denote the final pairs by (Nᵢ,Hᵢ). All have equal degree 1152. At good primes the starting pair has no common zero and the multiplication maps have good reduction. Here every prime dividing D is bad, as is checked directly from the coefficients. Thus common factors occur only at the enumerated bad primes.

For each bad prime ideal the verifier works on (z,1) and (1,z), restricting z to the maximal ideal in the second chart. It recomputes the first three multiplication steps. On every disc substitute centre plus uniformizer to the current depth times an indeterminate. Divide the two polynomials by the smallest valuation among all their coefficients and reduce. If the residue pair on a child is nonzero, its common valuation is fixed throughout the child. Retain this conclusion when the reduced point is nonsingular, as tested by the cubic derivative or ordinate, including infinity. Otherwise subdivide. A disc is discarded only if the square class of the curve value is constant and nonsquare. The unit threshold is 2e+1 digits at 2 and one at odd places. Uncertain classes may be retained. The computation stops only after covering all possible points. For the final doubling the common valuation is multiplied by four, since the primitive duplication pair at a smooth point has no common zero. The smooth subgroup is preserved under doubling.

This gives 458,752 combinations of local patterns for seed 7 and 27,648 for seed 18. Let cᵢ be generators of the corresponding products of prime powers. The two differences of log cᵢ against log c₀ give 28,672 and 6,912 distinct vectors modulo p⁵ respectively. Global unit choices disappear in the logarithm. Independent choices at different primes give an upper set, which suffices.

## The quadratic identity

Work on the subgroup of points smooth at every finite prime and formal at p. For a point R write X(R)=n/d₀ in primitive coordinates, using (1,0) at the origin. Write L(R)=log n, z=Log(R) in the invariant differential dX/(2Y), and use the local logarithm killing p and roots of unity. In the Laurent expansion at the origin choose

    φ″(z)=−(X(z)−z⁻²),   φ(0)=φ′(0)=0,
    σ(z)=z exp φ(z),     G(z)=log(X(z)z²)+2φ(z).

Then H(R)=L(R)−G(z) is quadratic. Here is the justification. For two distinct abscissae the symmetric Kummer polynomial of the sum and difference has leading coefficient (n₁d₂−n₂d₁)². It is primitive locally. Indeed if the reduced abscissae differ this coefficient is a unit. On the diagonal the other coefficients specialize up to units and signs to the duplication pair, which is primitive at smooth reduction. Explicitly its numerator at finite X is F′(X)²−4(2X+a)F(X) for F=X³+aX²+bX+c, with denominator 4F(X). The numerator is a unit at infinity in homogeneous coordinates. Gauss's lemma gives the product of primitive denominators up to a unit.

The classical formal sigma addition identity gives σ(z₁+z₂)σ(z₁−z₂)=±(X₂−X₁)σ(z₁)²σ(z₂)². Translating the cubic to short form changes sigma by an exponential of a quadratic, which cancels. The identity follows as a power-series identity in characteristic zero and converges here on p times the integer ring. Taking logs in H=log d₀−2log σ yields the parallelogram identity. For equal or opposite points use the duplication identity σ(2z)=±2Yσ(z)⁴ and primitive denominator 4F(X)d₀⁴. The origin is immediate. Hence ordinary polarization gives a quadratic form.

U,V have smooth reduction everywhere, checked at all bad places. Their logarithms divided by p reduce in the integral basis to (7,0),(14,11) for seed 7 and (5,0),(7,3) for seed 18. Both matrices are invertible modulo p. The points span a finite-index subgroup by the rank bound. Therefore H(W)=q(α,β) with (α,β) obtained by resolving Log W in those two logarithms. This follows by clearing the finite index and using homogeneity. The coefficients are H(U), H(V) and H(U+V)−H(U)−H(V), all divisible by p. The verifier recomputes the principal numerator ideals and verifies their generators.

Subtracting the projection-zero equation removes the common homogeneous scaling. The function being sieved has the two components, i=1,2,

    fᵢ = [log Nᵢ − q(αᵢ,βᵢ) − G(zᵢ)] − [log N₀ − q(α₀,β₀) − G(z₀)].

Each global point has fᵢ=log(cᵢ/c₀). This equation is independent of the sign of w.

## A uniform bound in place of sampling

All valuations below have vₚ(p)=1. Use the maximum norm in the integral basis and on pairs of outputs. The crucial cancellation follows from (X′)²=4F(X) and X″=2F′(X). With u=1/X,

    u″=2+4au+6bu²+8cu³,     u(0)=u′(0)=0,
    G″=(log X)″−2X=−2bu−4cu²,     G(0)=G′(0)=0.

Thus u and G have integral derivatives of every order at zero by induction. This assertion concerns derivatives, not ordinary Taylor coefficients. Their coefficients of degree n have valuation at least −vₚ(n!). In particular the series and their derivatives converge on pO. The same construction gives convergence of φ by dividing u by z², inverting the resulting unit series on pO and integrating twice. More explicitly the degree n coefficients of u/z² have loss at most (n+1)/16, hence at most n/8 for positive n. Inversion preserves the latter bound by the geometric series. In φ the coefficient at n≥2 loses at most n/8+vₚ(n(n−1)), so φ takes pO into pO and its exponential converges.

Use the v coordinate, the reciprocal coordinate at infinity, or w at a simple branch root. On one residue disc fix an analytic lift. In the nonbranch chart Hensel lifting gives the local square root with integral coefficients about every centre. At a branch point solve for v in w² instead. The projections extend integrally at p by good reduction and the homogeneous formulas. The derivative of zᵢ is the pulled-back regular invariant differential with integral local coefficients. For increments h in pO the degree n term of its integral loses at most vₚ(n). Likewise the derivative of log Nᵢ is Nᵢ′/Nᵢ with Nᵢ a unit. Therefore both increments are at most |h| and their first-order remainders at most |h|², since n−2≥vₚ(n) for n≥2. The same bounds apply to G at every z in pO by the integral derivative bounds and n−2≥vₚ(n!) for n≥2.

The coordinate map from z to (α,β) is linear over Qₚ with norm at most p. Its values are integral. The quadratic form has coefficients in pO. The quadratic part of its increment is bounded by p|h|², and the term from the remainder of the coordinate increment is bounded by |h|². Consequently at **every** centre y on the disc,

    ‖Df(y)‖ ≤ 1,     ‖f(y+h)−f(y)−Df(y)h‖ ≤ p|h|².

For two-point injectivity one also needs control of the varying derivative. The derivatives of z and log N are integral series, so their variations are at most |h|. The corresponding variation for G′ follows from the same factorial estimate. The product rule for q gives ‖Df(y+h)−Df(y)‖≤p|h|. This handles the two Qₚ coordinates independently of any holomorphy assumption on the coordinate extraction.

At all eight centres the two columns measured at step p³ have a unit minor after division by p³. The estimate proves the finite differences give the true derivative modulo p. On the whole p³-disc the derivative remains an isometry. Applying the remainder estimate at either of two points gives ‖f(y)−f(y′)‖=|y−y′|. Thus each such disc contains at most one abscissa attaining its unique possible right-hand side. No random samples enter this argument.

## Why five digits suffice

Only terms through degree four are needed modulo p⁵. The identities above and t=−X/Y give

    z=t+(a/3)t³ mod p⁵,     G(z)=−(b/6)z⁴ mod p⁵,
    z²=u−(a/3)u² mod p⁶.

The last remainder uses evenness. All omitted terms satisfy the required valuations by the derivative bounds or the integral formal differential. For an arbitrary image recover (z/p)² modulo p⁴, then a square root up to sign. If the root has valuation one, dividing out p² before extraction determines the root modulo p³, sufficient for any quadratic form modulo p⁴. If the square is zero modulo p⁴ the quadratic contribution vanishes modulo p⁵. The sign cancels. All modular operations use an extra digit. In the logarithm of a unit use log(N²⁸⁸)/288 with the first five terms.

At level two every lift is evaluated directly. Each later parent is evaluated afresh. Two additional evaluations give the linear change on its children because 2r−1≥r+1 for r≥2. This avoids carrying a rounded prediction into another refinement.

| Seed | Tested at level 2 | Left at 2 | At 3 | At 4 | At 5 |
|---|---:|---:|---:|---:|---:|
| 7 | 40,460 | 1,904 | 443 | 23 | 5 |
| 18 | 40,460 | 1,944 | 27 | 3 | 3 |

## Arbitrary branch depth

By symmetry it suffices to consider the disc v≡s. Write j=vₚ(w)≥1 off the branch itself. Then v−s has valuation 2j. The three formal parameters are odd integral series in w with leading squares 4,15,13 for seed 7 and 4,16,2 for seed 18 modulo 17. These come from evaluating u/w² at w=p, valid since u=z²+O(z⁴). The leading factors themselves are rational modulo p because the maps and branch are rational. The verifier checks that q divided by p is nonzero on every nonzero residue direction. Therefore each difference of q-values has exact valuation 2j−1 by the unequal squared factors. The log numerator changes only at order 2j and G at order 4j or later.

For j≥2 the right side would match the centre modulo p³. Exactly one right side does so. Its exponent differences agree prime by prime with those of the centre numerators, which have no other prime factors because the image is infinity. The match is exact, contradicting the nonzero leading difference. At j=1 enumerate w directly. Substituting v=s+w²/f₅−f₄w⁴/f₅³ modulo p⁶ suffices. The survivor counts are 32,32,0 for seed 7 and 28,4,0 for seed 18 at levels two through four. This treats all six branch discs, however close to a branch point.

## The two fixed centres

The genuine centres are 2, 1/2, −1 for seed 7 and 0,1,∞ for seed 18. Substitution supplies the two signs at each. Each of the remaining two centres for seed 7 solves v²−v+1=0 in Q(√−3). At either fixed value, the homogeneous rotation (A,B)↦(B,B−A) multiplies the pair by a sixth root of unity. Degree 1152 is divisible by six. Thus all three homogeneous images agree exactly, giving f=0, and the zero right side is present. The local ordinate exists because 133³ is a unit and every nonzero rational residue is a square in F₂₈₉. The persistence here follows from symmetry, beyond the finite precision checked.

The rotation preserves the entire small disc isometrically. A global point and its rotation must attain the same unique right side there. Injectivity forces their abscissae to agree, so the point lies over the fixed centre itself. But S(v)=133³ has no square root in Q(√−3). Both discs are excluded.

## The extra field

The quartic field is Q(√5,√−7). The two projections φ and φρ have independent pulled-back differentials, proportional to (1−2v)dv/w and (1+v)dv/w up to signs. Hence the Jacobian is isogenous to E². For seed 18 the 5 and −35 twists have rank upper bound zero. The subgroup fixing √−7 acts trivially on the Jacobian modulo torsion. The good completely split primes 29,71,151 give Jacobian orders 1296,3600,18496 with gcd 16. Full torsion injects at each since the odd degree-one formal kernel is torsion-free. The six rational branch points already give all 16 two-torsion points.

Embed at the rational point at infinity of the quintic. For the nontrivial automorphism fixing √−7 we obtain 2σP linearly equivalent to 2P. If distinct, both must be branch points by uniqueness of the genus-two degree-two pencil. All branch points are rational. Thus every point descends to Q(√−7), and all twelve persist over the quartic field.
