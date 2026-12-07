# Inert-17 II — exact rank screen, norm heights and a universal fixed-centre derivative

## Provenance and status

Continuation of the Inert-17 symmetry extension, source register from Crest–Root Calculus commit `4994880b5018e58feae2cc3454df71eb13b57557`, `research/field-descent/quadratic/targets.json.gz` (the two later closed targets are removed). See the source `INERT17.md` for the primitive Kummer/sigma proof and analytic estimates. This package is an independent standard-library implementation of the stated rank and local computations. It does not assert any additional complete Mordell list. The checkpoint remains 991/1248. No repository/site changes have been made. PARI/Sage are not installed; exact integer and rational arithmetic is used instead.

## 1. Exact elementary rank certificates

For normalized curve `w²=c F_s(v)`, set `D=-c[s(s-1)]²`. The degree-two projection `X=D v(1-v), Y=Dw` has split elliptic cubic with roots

    e_1=c[s(s-1)]³, e_2=c s³, e_3=-c(s-1)³.

The quadratic character decomposition gives `rk E_c(K)=rk E_c(Q)+rk E_sf(cd)(Q)` for `K=Q(sqrt(d))`. The split 2-descent sends a nonbranch point to the classes of its three root differences, replacing a zero difference at a root by the product of the two other differences. A class at an odd good prime is trivial in valuation parity: integral points have at most one divisible factor, and a nonintegral abscissa has even negative valuation. Include 2 and all primes dividing root differences, and the real signs +++ and +-- for increasing roots.

`rank_screen.py` independently enumerates the local classes. For integral x, choose a closest root e_i. Put x=e_i+p^n u, u a unit, n maximal among the valuations of x-e_j. Use unit precision one digit for odd p, three for 2. Every other root difference has valuation at most n, hence its class is decided by this precision. Beyond the maximum valuation of root differences plus three (odd p) or five (2), only the nearest-root valuation parity changes; two successive stabilized values cover both parities. For a negative valuation at odd p all three factors have the same class and their square product forces the trivial class; at 2 the case valuation -2 is handled separately by (u-4 e_i) modulo 8 and all valuations <=-4 again force the trivial class. The product-square test and all torsion images are included. Intersect exact local sets with the global signed squarefree candidates and obtain a finite upper set of Selmer classes; rank is at most log2(size)-2. This argument requires no BSD or Sha finiteness assumption.

The screen matches both original rank-one Inert-17 models and covers all 27 unfinished normalized quadratic targets. For s=13,c=-1 the upper bound is 2, and the independent points (-1356165,2118137868) and (-294060,549869892) have Kummer classes (11,-1727,-157) and (5181,-1727,-3), independent modulo the rational two-torsion classes. The rational torsion has order 4 by good reductions (orders 24 and 52 at 17 and 43, for example). Thus rank=2. The twist c=3 has the non-torsion point (13733616,21026912400) and rank upper bound 3. Its torsion is also of order 4 by good reductions. Therefore the original six-path target (13,-3,-1) has quotient rank between 3 and 5 inclusive, not 2. No two-generator argument is possible for its full Mordell-Weil group.

Seven targets have character upper bounds (1,1). Six have both lower bounds equal to one, from explicit non-torsion points verified in `basis_witnesses.py`; the missing witness is for s=5,c=2 (the second character of (5,2,1)). For each lower bound, torsion order 4 is checked by the gcd of good reduction orders, and the point's Kummer image is independent of the two-torsion images. All six have good inert reduction at 11 and trace zero over F_11, so Frobenius squared is multiplication by -11 and [12] kills the reduction group over F_121. Multiplication by 24 is formal at 11. The exact rational group-law calculation also checks smoothness at every bad place for the two basis points and the unit determinant of their formal logarithms divided by 11. This checks the basis, not yet every projected point.

## 2. Norm-valued height

Let E_0 denote the subgroup of points with nonsingular reduction on the chosen integral Weierstrass model at every finite place, and E_1 at the selected good prime p. On the intersection define numerator/denominator fractional ideals n_R,d_R from the primitive Kummer coordinates of X; at infinity use the unit ideals. Define

    H_N(R) = log_p Norm(n_R) - Tr G(z_R),
    G(z)=log(X(z) z²)+2 phi(z), phi''=-(X(z)-z^-2).

Take the norm of the primitive Kummer denominator identity in the source Inert-17 proof. Gauss's lemma and nonsingular reduction ensure the local common ideal is trivial for the primitive symmetric Kummer pair. Multiplicativity of ideal norm then gives the same parallelogram identity after taking the p-adic logarithm of the positive rational norm. Equivalently use `log Norm(d_R)-2 Tr log sigma(z_R)` and the sigma addition identity. At equal/opposite points use duplication as in the source proof; the origin is immediate. Thus H_N is quadratic. No principal generators are needed, and norms kill all global unit ambiguities. A rational point U and a trace-zero twist point V span the rank-two group modulo torsion over Q. By conjugation, their polar cross term vanishes. The quadratic function extends by clearing finite index, so on the smooth formal subgroup its value is `q_N(z)=H_N(U) alpha²+H_N(V) beta²`, with alpha,beta resolved from the two formal logarithms (nonzero determinant as checked). This establishes the norm-height equation for arbitrary projections once their smoothness is certified. For integral z in pO the height coefficients have valuation at least 1; the log-coordinate map has norm <=p by the checked basis.

On a nonbranch disc define the analytic norm-height sieve function

    b_i(v)=log_p Norm_{K_p/Q_p} N_i(v)-q_N(z_i(v))-Tr G(z_i(v)),
    f_N=(b_1-b_0,b_2-b_0).

N_i and L_i are the homogeneous Kummer numerator and denominator for [m] projection i, with degree n=2m². At the good inert place N_i is a unit and each z_i is formal for m=24. Sign changes of z do not change q_N or G. For a global point with smooth projected images, the right side is the logarithm of the ideal norm ratio of the common contents. All actual contents are supported at bad primes. This analytic map is defined locally irrespective of whether all global images are known to be smooth; the latter is necessary to use it as a global sieve.

## 3. Universal derivative theorem at the order-three fixed centre

Let alpha satisfy alpha²-alpha+1=0 in the local quadratic extension, beta=1-alpha. In the elliptic cubic `Y²=X³+aX²+bX+c0` one has b=3D²,c0=-D³. At X=D, the tripling division polynomial is

    psi=3X⁴+4aX³+6bX²+12c0X+4ac0-b².

The homogeneous tripling numerator in affine X is `P_3=X psi²-4F R`, with R as in `norm_local.py`. Direct polynomial substitution gives

    psi(D)=0,
    P_3(D)=64 D^6 (3D+a)^3,
    P_3'(D)/P_3(D)=3/D.

At a good prime not dividing 6D(3D+a) the fixed abscissae project to nonzero 3-torsion. Multiplication by m=3*2^k sends them to the origin, and the tripling denominator has a zero of at least order two. Each subsequent duplication multiplies the logarithmic numerator derivative by four (its numerator is N^4 plus terms containing the denominator), giving the derivative `(m²/3)/D` in X. Consequently the logarithmic numerator derivative in v for the zeroth projection is `(m²/3)(1-2v)` at alpha. Both q_N and G have zero derivative because z_i=0. The other projection numerators satisfy

    N_1(v,1)=(1-v)^n N_0(rho v,1),
    N_2(v,1)=(-v)^n N_0(rho² v,1),  n=2m².

Using rho'(alpha)=alpha² and (rho²)'(alpha)=-alpha, subtraction simplifies exactly to

    Df_1(alpha)[h] = -m² alpha h,
    Df_2(alpha)[h] =  m² beta h

before taking trace (the original vector-valued numerator map), and for the norm-height formulation

    Df_N(alpha)[h] = (-m² Tr(alpha h), m² Tr(beta h)).

The same holds at beta with alpha and beta interchanged. The trace pairing is perfect over an unramified quadratic extension at odd p. The two linear forms are independent if p>3, since alpha-beta=sqrt(-3) is a unit, so the determinant is a unit for p not dividing m. In coordinates alpha=(1+t sqrt(d))/2 and h=x+y sqrt(d), the matrix is

    [ -m²    -m² t d ]
    [  m²    -m² t d ]

with determinant 2m^4 t d. This replaces empirical finite-difference verification at order-three fixed centres by a uniform symbolic result. The original Inert-17 Taylor bounds apply to the norm variant at p=11: integral pulled-back differential and numerator-log derivative, factorial estimates for G, coordinate map norm <=p, height coefficients divisible by p. Taking trace is integral. The first-order remainder is <= p|h|² and the derivative variation <= p|h|. Thus on the p² disc about a fixed centre the map is an isometry (and in particular injective); one may use the smaller p³ disc as in the original proof. At the centre the map is zero because the equal-degree rotations only multiply homogeneous pairs by a sixth root of unity and the degree is divisible by six.

`norm_local.py` evaluates the actual normalized tripling/duplication map and q_N and G through precision p^5 using the original formal identities `z=t+(a/3)t³`, `z²=u-(a/3)u² mod p^6`, and `G(z)=-(b/6)z⁴`. These identities follow from the formal differential and the integral-derivative equation G''=-2bu-4c0u². It checks the centre zero and exact finite differences with step p³. For all six verified bases, p=11,m=24, alpha mod p=6+sqrt(d) and d mod p=2. The columns are (7,4),(6,6); determinant 7 mod 11, matching the formula. No fixed order-three abscissa is globally defined in any of the six real quadratic fields.

For an actual global exclusion of an entire stable disc, every possible norm-content right side must be accounted for. If there is only one possible right side on a disc, symmetry forces an abscissa at the centre by injectivity; more generally if at most two right sides survive on a stable disc with no global fixed abscissa, the capacity theorem excludes the disc. The universal derivative alone does not bound the number of right sides. Once smoothness and finite content lists are established, sufficiently deep fixed discs are excluded automatically: nonzero right-side log norm ratios form a finite set, so their valuations have a finite maximum. This gives an effective deep-disc cutoff from the exact finite content list. No assertion of a specific cutoff or full-disc exclusion is made before that list is complete.

## 4. First local content certificates, target (3,2,1)

The elementary ball arithmetic in `content_local.py` certifies the common exponent of the unreduced homogeneous Kummer coordinates, normalizing at each stage and tracking the degree-weighted content. A local ball contains all values in the specified congruence class, and multiplication propagates the minimum precision of the two linear error terms. A cell is discarded only if the sextic's value is provably nonsquare throughout; uncertain cells may be retained. The recursion covers both primitive projective charts. A retained pattern requires all three normalized images to have nonsingular reduction. The ramified prime above 2 gives 190 visited nodes, max depth 7, 3 patterns; the inert prime above 3 gives 38 nodes, max depth 2, 4 patterns. Both were replayed. The places above 5 and 7 are still unfinished (timeout); this is only a partial covering, not a full global numerator-content certificate. Exact patterns are in the two separate prime JSON files. For a split rational prime the local pattern is an upper set independently at each of the two primes. The precision scheme is conservative; a future faster polynomial Gauss/cluster implementation is preferable to repeated interval evaluation.

## Replay

Python 3.10+ standard library, assertions enabled; run in the extracted package directory:

    python replay_rank.py
    python basis_witnesses.py
    python norm_local.py
    python content_local.py 3 2 1 2
    python content_local.py 3 2 1 3

The last two commands write a per-run temporary `contents_3_2_1.json`; compare to the separate `contents_3_2_1_prime2.json` and `contents_3_2_1_prime3.json` respectively. Running with no prime filter starts a full bad-place calculation; 5 and 7 did not finish within the execution limits. The C++ search is optional and not used to establish any upper bound. All listed points are independently verified by the Python witness script.

Next: finish the 5/7 partitions, construct the finite norm-log RHS pairs, compute the stable-disc capacity at 11, and combine with covering square-class constraints to resolve remaining nonsymmetric orbits. This is the route toward new complete rows, not a claim of closure.
