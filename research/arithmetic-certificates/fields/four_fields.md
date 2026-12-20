# Four rational fibres with exactly two cubic directions

The rational parameters **56, 1512, 6326 and 15896** give four degree-twelve fibres of the Crest–Root cover. Their four cubic splitting fields have a common sign field ℚ(√2). After adjoining that field, the four order-three characters run through the entire projective line over 𝔽₃ in a plane. Their quadratic companions are independent modulo the sign. The joint Galois group is

    (C₃² ⋊ C₂) × C₂⁴,     order 288,

with simultaneous inversion by the indicated C₂. The certificate also gives a composition rule for constructing prescribed dependencies directly in the parameter.

## The cover and the cubic

Write R=x(x²−9)/(x²−1), U=R²+729/R², A=R+27/R and B=R−27/R. Then A²=U+54 and B²=U−54. Put z=x−3/x. Direct cancellation gives

    B=z(z²−36)/(z²−4).

At U=54+2t² take B=t√2 and a=2(t²+54). The three z-values satisfy z³−Bz²−36z+4B=0. Squaring gives the rational cubic H(Y)=Y(Y−36)²−2t²(Y−4)² in Y=z². Neither Y=4 nor Y=36 is a root for the nonzero t used here. In particular z=B(Y−4)/(Y−36) is recovered over the sign field. The discriminant of H is 2t²[256(t²+54)]², as the verifier checks.

Let h=√−3, E=ℚ(√2,h) and d=3√−6, choosing √−6=√2 h. The substitution

    w=(z−2h)/(z+2h),     w³=V(t)=(t−d)/(t+d)

conjugates the cubic to a pure cube equation. Indeed (z−2h)³=z³−36z−6h(z²−4). Since E contains the cube roots of unity, all three roots are obtained at once over E. For t=1 and 27 the norms t²+54 are 55 and 783. At primes over 5 and 29 respectively the corresponding ratios have valuation ±1, while the other ratio has valuation zero. These primes are unramified in E and cannot divide both conjugate factors since they do not divide 2d. Thus the two classes are independent modulo cubes.

## Two explicit intertwining formulas

Multiplication V(s)V(t)=V((st−54)/(s+t)) holds wherever the displayed terms are finite, with V(∞)=1. For t=1,27,56,89 it gives

    V(56)=V(1)V(27)V(0)³,
    V(89)=V(1)V(27)⁻¹V(9)³.

Consequently we may choose w₅₆=−w₁w₂₇ and w₈₉=V(9)w₁/w₂₇. The inverse z=2h(1+w)/(1−w) and Y=z² supply the root maps. These intertwiners are defined over E. The same formulas, read backwards, recover either missing first root from either dependent one and the other first root. This realizes the rows (1,0), (0,1), (1,1), (1,−1).

Here is the degree argument without any independence assumption about the original fields. Over E the first radical generates a cyclic cubic extension. If V(27) had a cube root there, that root would be an eigenvector of its generator and hence a scalar times one of 1, w₁, w₁². This contradicts independence. Thus the two radicals give degree nine. Each of the four cubics remains irreducible over E, by the same class calculation and the rational inverse coordinate. Its splitting field over ℚ has group S₃ by irreducibility and the discriminant. All have the same quadratic field K=ℚ(√2). Their compositum over K is a 3-extension, hence disjoint from E/K of degree two. Therefore the degree over K is nine and the two dependencies descend. The compositum embeds in four copies of S₃ with a common sign. Any lift of the nontrivial sign has order two and inverts every cubic direction.

## Lifting to degree twelve

The four classes of a in order are 110, 174, 1595 and 638. With 2 they have rank five over 𝔽₂ on primes 2,3,5,11,29. The only quadratic subfield of the cubic compositum is K, by the inversion action. The four additional square roots therefore multiply the joint degree by sixteen.

For clarity the field of the original fibre really is the indicated product. The maps x↦(x+3)/(1−x), x↦−x and x↦−3/x generate twelve distinct rational deck maps of the degree-twelve U. They act transitively on an unbranched fibre. The replay checks squarefreeness for each specialization. A single root therefore generates all twelve roots, contains √a and contains all three Y-values. Those values exhaust H since the map x↦(x−3/x)² has degree four. The subfield so obtained has degree twelve, forcing equality. The central involution x↦−3/x fixes z and negates A, giving precisely the asserted marking.

## A reusable construction

More generally, for this common sign, products of V-values give sums of cubic characters. For r=(st−54)/(s+t), one has r²+54=(s²+54)(t²+54)/(s+t)². Multiplying a product of nontrivial total cubic class by V(s)³ leaves its cubic class unchanged. Modulo the sign squareclass 2, the extra quadratic coordinate acquires the class of s²+54 because the norm of a product is multiplicative and the normalization contributes a rational square. One may choose a new prime dividing s²+54 exactly once and avoiding all previously used norms. To see that infinitely many primes occur, for any finite list containing 2 and 3 take s a nonzero multiple of 54 times their product. Then (s²+54)/54 is greater than one and coprime to the list. A root at a fresh prime is simple, so one may lift it away from the unique root modulo its square. This supplies independent new quadratic coordinates successively, excluding the finitely many degenerate parameters. The four small integers above need no search or existence assumption for verification.

**Replay.** Run python four_fields.py with SymPy installed. The script checks the cover, the cubic, both composition identities, the valuation inputs and all 31 nonempty products of the five squareclasses. This is an explicit solvable example. It gives no general nonsolvable inverse Galois construction.
