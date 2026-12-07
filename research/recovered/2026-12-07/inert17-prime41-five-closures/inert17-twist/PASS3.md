# Inert-17 III — reflection descent and a twelve-point orbit

## Result and scope

For the unfinished normalized target `(s,d,c)=(3,2,1)`, on the quintic

    y^2 = 5880 x^5 + 11501 x^4 + 8630 x^3 + 3113 x^2 + 540 x + 36,

we independently verified twelve additional nonrational points, one full S3 orbit of abscissae with both signs. The lower bound is now 24 projective points. The six formerly unresolved covering paths are all realized by this orbit. The arithmetic below reduces any further nonrational orbit to a single conjugate pair of rational-parameter 11-adic discs. There are at most two nonrational orbits in total. With the inherited complete rational-abscissa lists for scales 1 and 2 in the source register, the projective count is either 24 or 36. This pass does not independently reprove those rational lists. No additional complete curve–field row is claimed and no repository/site changes were made. Source: Crest–Root Calculus commit `4994880b5018e58feae2cc3454df71eb13b57557`, `research/field-descent/quadratic/INERT17.md`, `targets.json.gz`, `finish.py`, `square_cover.py`. See `PROOF.md` for the previous rank and norm-height proof dependencies.

## 1. Local contents and the limitations of a norm-height-only sieve

The homogeneous Kummer multiplication pairs for [2] and [3] commute exactly: both compositions give the same rational map and their numerators are monic of the same degree. Thus [24] can be composed in order 2,2,2,3. At each bad place the code enumerates the smooth projective Kummer residues and checks that both pairs are primitive there and map into the smooth locus. Once a normalized pair reduces to this locus, each remaining multiplication scales the prior content by its degree and contributes no further content. The exact ball arithmetic from the previous pass then covers both primitive charts. Nonsquare cells are discarded only when their class is determined. This produces 3,4,4,2 patterns at rational primes 2,3,5,7 respectively; at 7 use two copies independently. Every global projection is smooth after multiplication. The 192 combinations reduce to 48 distinct norm-content exponent vectors, with 48 distinct log pairs modulo 11^3 and 12 modulo 11^2. No RHS is zero modulo 11^2. The two order-three fixed discs modulo 11^2 are excluded by the universal derivative and local Taylor bounds in the previous pass.

The nonbranch sieve retains 1056,5574,7488 lifts modulo 11^2,11^3,11^4 respectively. Among the level-four survivors there are 918 depth-two discs, 882 with unit determinant. On each depth-two disc the derivative is constant modulo 11 by the previous Taylor estimate, so every congruent RHS has a unique preimage by the multivariable Hensel theorem (apply successive lifts). This accounts for at least 3528 persistent local solutions of the relaxed norm-height equation, not global points. Thus refining this relaxed sieve alone will not close the target. At the six branch residues it suffices by symmetry to work at v=3. Leading formal-log squares are 4,3,5 modulo 11, and q_N(z)/11 on z/11 is 8 a^2+7 b^2, anisotropic. For j=ord_11(w)>=2, the q_N difference has valuation 2j-1, while numerator logs vary at order 2j and G at order >=4j. Exactly one RHS matches the branch centre modulo 11^3, and its exact exponent vector is that of the global branch centre itself. Consequently no off-branch point at j>=2 satisfies the equations. Shallow-branch counts at levels 2..5 are 12,66,44,44; these are counts of ordinate lifts, not of points.

## 2. Independent square-class covering and trace relations

Write `v=3+1/x`, `w=(v-3)^3 y`, and let F be the product of the six linear forms in `real_cover.py`. The field has ring of integers Z[sqrt(2)] and class number one by the real quadratic Minkowski bound sqrt(8)/2<2. The fundamental unit is 1+sqrt(2): a unit between 1 and 1+sqrt(2) in the positive embedding would have conjugate of absolute value <=1, forcing integer coefficients in the expression a+b sqrt(2) to be too small for another unit. The S-unit squareclass basis for primes over 2,3,5,7 is `-1,1+sqrt(2),sqrt(2),3,5,3+sqrt(2),3-sqrt(2)`. The two last factors have norm 7. All other primes have even valuations in the ratios of branch forms, by primitive projective coordinates and unit pairwise determinants. Each mask labels a product of these seven basis elements modulo squares. Away from branches, enumerate local form classes in both charts, refining until at most one is uncertain, then force its class from the square-product identity (an upper set). At dyadic places unit squareclasses are determined modulo the fifth uniformizer power. At odd places one digit suffices after factoring valuation. For split primes the squareclass of each basis element is evaluated at a lifted root of 2, with enough precision. The two real embeddings supply sign conditions. Intersect all linear images of the global masks with the local sets. The independent implementation gives exactly 15 paths, agreeing in count with the source. Six are excluded off the branches by four-form covers of rank zero: their Kummer upper sets have size four, and the torsion order is four by odd good reductions. The quartic transformation in the source proof identifies three ratios of forms with the cubic Kummer coordinates up to fixed constants. Four is therefore a certified rank-zero upper bound on the quotient by doubling, not a heuristic.

For the other nine paths, the rationally represented four-form twists are tested by exact rational two-descent. If one rational character has rank zero and rational torsion order four, a nonrational abscissa must obey a translation-by-nonzero-two-torsion relation between its elliptic image and its conjugate (or negative conjugate, whose abscissa agrees). The norm Kummer coordinates of the trace torsion point determine which translations are permitted. Intersecting these relations yields three paths with no nonrational points and six with one common reflection each. All six have nonrational squareclasses, so do not contain rational abscissae. The three relations in v are

    conjugate(v) = 1-v, 1/v, or v/(v-1).

These reflections are conjugate by the S3 action. By applying a rotation it suffices to consider the first relation. The two paths on that relation are conjugate (masks [34,35,96,98,3,0] and [67,66,96,99,2,0]). Thus v=(1+t sqrt(2))/2 with t rational and nonzero.

## 3. Rational reflection equations

Put A=25-2t^2, B=18t^2-1, C=4-2t^2. Direct substitution gives F(v)=ABC/16. The norms of form ratios along either of the two paths give A/B=7 times a rational square and C/B a rational square. Since A,B,C must have the same sign, 1/18<t^2<2. The condition F(v) square in Q(sqrt(2)) means ABC is a rational square or twice one. Hence one of the following two systems must hold, with rational u,r,z:

    A=u^2, B=7r^2, C=7z^2; or
    A=2u^2, B=14r^2, C=14z^2.

For t=m/n in lowest terms the first system is impossible at 5: A's square condition forces 5|m, then the B/7 condition has nonsquare residue 2 times n^2. The second system survives the local tests through primes below 300; this is not a global solution theorem. It has the exact solution t=1/2, with v=(2+sqrt(2))/4, w=49 sqrt(2)/16. In the quintic chart x=(-20-2sqrt(2))/49 and y=(-302-530sqrt(2))/2401. Apply the order-three rotation and reflection, and both ordinate signs. The six distinct nonrational abscissae are (-20±2sqrt(2))/49, (-1±2sqrt(2))/7, (-3±sqrt(2))/14. `exact_orbit.py` verifies each ordinate and computes the six squareclass masks; they agree exactly with the six open paths. It also verifies the twelve previously listed points (including infinity). These points were absent from the prior unfinished normalized target's finite_x list; we do not claim a literature-wide novelty search.

## 4. Path-conditioned norm contents and an upper bound

On the trace-one line, conjugation exchanges projections 1 and 2. At ramified and inert bad places the homogeneous primitive content triples satisfy m1=m2, since conjugation is an isometry and any change of primitive representative is a unit. At both places over 7 all possible triples have equal entries. The four symmetric norm RHS possibilities reduce to exactly one by redoing the local partitions in the rational parameter t, keeping the path constraints and second square system. For each of 2,3,5, the only retained pattern is respectively (2304,2880,2880), (768,768,768), (0,0,0). Uncertain local classes are retained where necessary, so these are upper sets. The norm RHS is exactly (576 log_11(2),576 log_11(2)). Modulo 11^5 this is (87868,87868).

At 11 the trace-one line has no branch residue. The path constraints leave t mod 11 in {1,5,6,10}, and the square system eliminates 1 and 10. Evaluating the height map on all lifts through level five, with the restricted RHS, leaves precisely four t residues modulo 161051: 101293,80525,80526,59758. Their depth-two residues are 16,60,61,105; their first scalar derivatives modulo 11 are 5,6,5,6. The previous Taylor estimates restrict to the rational t line (the coordinate map v=(1+t sqrt(2))/2 is integral and unit at 11). A finite difference of step 11^2 gives the exact derivative modulo 11, since the remainder has valuation at least 3. The derivative varies by a multiple of 11 within each depth-two disc. The first scalar norm-height equation is an isometry on each such disc, hence has at most one root. This is an arbitrary-depth uniqueness bound, not a finite search claim. Two discs contain t=-1/2,+1/2 exactly; the remaining two are negatives of each other. Each nonrational global S3 orbit has exactly two trace-one abscissae, since a nonrational point has a unique conjugation reflection, and a reflection is centralized in S3 only by itself and identity. Thus the remaining discs allow at most one further nonrational orbit, of twelve points including signs. Combined with the inherited rational-abscissa certificate, the total is 24 or 36. Resolving rationality of the remaining conjugate pair is the only new nonrational completeness obligation for this target.

The optional bounded integer search examines the remaining two congruence classes, 0<t<sqrt(2), 18t^2>1, gcd(m,n)=1. The second square system forces n=2 mod 4 and m odd, by its first equation modulo 8. With n<=10^6 and n prime to 11, the exact integer search tested 679622 candidates; 3 passed the first square condition, 0 passed both first and second. This is a bounded negative result only; there is no a priori bound on the denominator of a possible additional point.

## Replay

Run with Python 3.10+ and assertions enabled in this directory. The scripts require only the standard library, apart from the optional C++ compiler for the bounded search. All earlier scripts and the input register are included. The local and covering computations in this pass are independent of PARI; the rational completeness upper bound inherits the source catalogue as specified above.

    python fast_content.py 3 2 1
    python sieve_norm.py
    python diagnose.py
    python real_cover.py
    python trace_cover.py
    python reflection.py
    python rational_reflection.py
    python reflection_contents.py
    python exact_orbit.py
    python final_isolation.py
    g++ -O3 search_reflection.cpp -o search_reflection
    ./search_reflection 1000000

The definitive receipts are `exact_orbit_3_2_1.json`, `reflection_contents_3_2_1.json`, `final_isolation_3_2_1.json`, `reflection_search.txt`. The original norm-height theorem, its assumptions, and its rank certificates are in `PROOF.md` and accompanying earlier scripts. No general effective Mordell theorem, new closed row or published site update is claimed.
