# Inert-17: equivariant descent and cyclic cubic lifting

## Scope and provenance

The source checkpoint is `4994880b5018e58feae2cc3454df71eb13b57557` in `towre676-cloud/crest-root-calculus`. See `research/field-descent/quadratic/INERT17.md`, `proof17.py`, `README.md`, and `targets.json.gz`. The included compressed register is the exact GitHub blob content retrieved at that revision (SHA-256 `ea0bc1df3a359e50aed1051d8baccff8c049f05da401eabc676007d20a8ec2dc`). It has 297 targets, 29 marked incomplete before the additional proof; remove `(12,-3,-1)` and `(7,-7,-7)`, the two targets resolved by Inert-17. They account for four curve–field pairs. The remaining 27 are normalized quadratic targets, not 27 original curve–field pairs. The second closed target is square-twist-equivalent over Q(sqrt(-7)) to the scale +1 model used in proof17.py.

This extension proves algebraic statements, classifies global special abscissae, and verifies finite-field lifting/orbits; it does not recompute the PARI rank bounds, bad-prime contents, high-precision local isolation, or establish any further complete Mordell lists. The checkpoint remains 991/1248, 257 open (52 two-character rows).

## Theorem 1. A uniform quotient and special-orbit classification

For nondegenerate rational s and nonzero c, let

    F_s(v) = (v-s)(v+s-1)(sv-1)((s-1)v-s)((s-1)v+1)(sv-(s-1))
    C: w^2 = c F_s(v)
    A=s(s-1), B=(s-2)(s+1)(2s-1), M=s^2-s+1.

Assume six distinct branch points, equivalently `A B M != 0`. Expansion gives

    F_s(v) = A^2 (v^2-v+1)^3 - M^3 v^2(1-v)^2,
    4 M^3 - 27 A^2 = B^2,
    4(v^2-v+1)^3 - 27v^2(1-v)^2 = ((v-2)(v+1)(2v-1))^2.

The transformations `r(v,w)=(1-v,w)` and `rho(v,w)=(1/(1-v),-w/(1-v)^3)` lift to the smooth projective model, satisfy the dihedral relations, and generate S3. On the abscissa line the only nontrivial stabilizers are at the order-three fixed roots of v^2-v+1, and the order-two orbits {0,1,infinity} and {-1,1/2,2}. All other orbits have size six.

* At v=0,1 and infinity, the local homogeneous sextic value is c times A^2, so existence is equivalent to c being a square in K.
* At v=1/2 the value is -c B^2/64, so the entire orbit exists exactly when -c is a square in K.
* At a root of v^2-v+1 the value is -c M^3, so this orbit exists exactly when sqrt(-3) belongs to K and -c M is a square in K.

For a quadratic field Q(sqrt(d)) a rational nonzero n is a square in K exactly when sf(n) is 1 or d: expand (a+b sqrt(d))^2 and use ab=0. Thus every special orbit is decidable by square classes. For all 27 open normalized quadratic targets, the order-three orbit is absent; 15 also exclude the first reflection orbit and 10 exclude the second. Three exclude all three orbits. In those three, the six branch points and the remaining full six-abscissa orbits imply #C(K) = 6 mod 12. More generally #C(K) = 6 + 6 e_plus + 6 e_minus + 4 e_rho mod 12, with e in {0,1} denoting existence of each complete special orbit. This counts projective points, including the two points above an even-sextic infinity when present.

## Theorem 2. The cyclic cubic lifting criterion

On the complement of v=0,1,infinity put

    T = (v-2)(v+1)(2v-1)/(v(1-v)), W = w/(v(1-v)).

Both are invariant under rho. The identities above give the quotient conic

    4 W^2 = c(A^2 T^2 - B^2).

It has the rational point (T,W)=(B/A,0). Set U=A T and V=2W. A line of slope h=V/(U-B) gives

    U = B(h^2+c)/(h^2-c), V = 2Bc h/(h^2-c).

Use the projective conic to include exceptional parameters; handle v=0,1,infinity separately. Lifting a finite conic point requires solving

    2v^3+(T-3)v^2-(T+3)v+2=0.

Its discriminant is (T^2+27)^2. For delta=sqrt(-3), alpha=(1+delta)/2 and beta=(1-delta)/2, direct substitution proves

    ((v-alpha)/(v-beta))^3 = (T+3delta)/(T-3delta).

For finite T with T^2+27 != 0, a point lifts to K if and only if the right side is a cube in L=K(delta). Necessity is immediate. If delta belongs to K, sufficiency follows by inverse fractional-linear substitution. Otherwise, if z^3 is the right side, its norm to K equals 1 because N(z)^3=1 and K contains no primitive cube root of unity. Hence the conjugate of z is 1/z; since conjugation swaps alpha and beta, v=(alpha-z beta)/(1-z) belongs to K. The denominator cannot vanish for finite T. Recover w=Wv(1-v). The three lifts are distinct and are related by rho. Exceptional T=±3delta correspond to the fixed abscissae from Theorem 1.

This is an exact cyclic-cover reformulation, not a termination theorem. A general algorithm to solve its cube condition over all K is not established. It suggests a cubic S-unit/norm descent in L, together with local prime screens. If T is rational and K quadratic, a nondegenerate lift v in K must actually be rational: the cubic either splits over Q or is irreducible of degree 3, since its discriminant is a nonzero square.

## Theorem 3. Fixed-disc capacity and equivariance

Let p>3 be a good prime and let D be a residue disc stable under an element g of prime order r (2 or 3) in the abscissa symmetry group. Assume its fixed-point equation has exactly one solution in D over the local field. If the global abscissa set in D has a certified upper bound m, then its cardinality has the form e+r n, where e is 0 or 1 according to whether the fixed abscissa supports a global point. Indeed the cyclic group acts on the global abscissae in D, and every nonfixed orbit has size r. If m<e+r, all global points in D have their abscissa at the fixed centre, or there are none if e=0. This extends the original unique-right-hand-side exclusion: for r=3 and e=0 even two potential abscissae suffice for exclusion.

For the original numerator-difference map f=(b1-b0,b2-b0), where b_i is the log-numerator minus quadratic and formal-sigma correction for projection i, the order-three lift cyclically permutes the projections. Equal homogeneous degrees cause the common normalization term to cancel. The corrections are sign-invariant; consequently

    f(rho(v)) = (f2(v)-f1(v), -f1(v)).

The order-two reflection similarly swaps f1 and f2. These identities apply whenever the maps, coordinate and logarithms are defined as in the original verifier; one must separately justify them for any modified implementation. At an order-three centre f=0, since the order-three output matrix has no fixed vectors in characteristic zero.

Suppose p is inert in K and p=2 mod 3, and the normalized derivative is integral in the coordinates of the original analytic bound. At a fixed centre, rho has derivative v^2, a primitive cube root in F_(p^2) outside F_p. The reduced derivative of f intertwines multiplication by v^2 on the two-dimensional F_p source with the output order-three action. The source is an irreducible F_p[C3]-module. Hence any nonzero reduced derivative is injective. With the uniform Taylor/remainder and derivative-variation bounds from the original proof (or an independently justified analogue at the selected prime), one nonzero direction at the centre suffices for the usual local isometry certificate. The original bound has not been generalized numerically to the other primes in this package; ranks, formal multiplier, integrality, and error bounds must still be checked. If the reduced derivative is zero the criterion gives no conclusion.

## Exact screen and replay

    python symmetry_screen.py

Requires Python 3.10+ and the included original `targets.json.gz`; no external packages. Assertions must remain enabled. The script selects p=17 whenever it is good and inert, and otherwise the first good inert p=2 mod 3. Good means p does not divide c A B M. It enumerates the residue field F_(p^2), checks the quotient and cube criterion independently against the original sextic at every abscissa, and groups all admissible abscissae under S3 and under S3 plus quadratic Galois conjugation. It includes the two closed targets as regressions. The resulting CSV has one row per remaining target.

Results: 16 targets at p=11, 4 at p=17, 3 at p=23, 4 at p=41. Across the 27 selected fields, 5715 finite T values admit a conic ordinate; the cubic-lift condition retains 2163 and rejects 3552 (62.15%). The count includes the two ramified T values per target, which are locally possible but do not have global fixed-centre points. The original sextic has 6462 admissible projective residue abscissae, grouped into 1122 S3 orbits and 729 joint symmetry/Galois orbits. These are finite residue counts and potential reductions in representative evaluations, not speed measurements or new global exclusions of whole discs. A representative sieve can reject an entire orbit because the global point set is stable, but cannot infer survival of every residue member merely from an upper-set test.

Immediate prime-17 targets: (13,3,-3), (13,-3,-1), (13,-7,-10), (15,5,1). The all-special-empty targets are (13,-7,-10) at 17; (14,13,3) at 11; (18,7,2) at 11. Prioritize (13,-7,-10) for the strongest geometric exclusion but note it has 96 unresolved squareclass paths; (14,13,3) is instead blocked only by the missing rational twist 39, so do not replace its existing simpler rational-stage plan. The next executable proof stage is rank/height and local-content recomputation, an equivariant p-adic capacity certificate per surviving disc, then point-count and original field transfer checks. No new complete case is claimed.
