# The auxiliary elliptic curve has rank three over F

Let F=ℚ(i,t), where i²=−1 and t⁵=t−1. On the archived model of E the cubic is h(X)=X³+a₂X²+a₄X+a₆. All coefficients and point coordinates are given in `rank-three.json` in the ordered basis 1,t,t²,t³,t⁴,i,it,it²,it³,it⁴. Each list of ten integers has one common denominator.

The three points G, P₂ and P₄ lie on E. The descent map takes their classes modulo 2 to X−η in the étale cubic algebra F[η]/h. At the prime above 17 specified by (i,t)=(4,9), h reduces to X³+3X²+5X+1, which has no root. Thus h is irreducible over F and E(F) has no nonzero point of order two.

Three degree-one places of the cubic algebra give the following quadratic residue characters for the displayed points.

| p | i | t | η | G | P₂ | P₄ |
|---:|---:|---:|---:|:---:|:---:|:---:|
| 29 | 17 | 27 | 17 | − | + | − |
| 29 | 12 | 27 | 16 | − | + | + |
| 193 | 112 | 32 | 9 | + | − | − |

At these places each X−η is a unit. A global square unit has square residue. The three bit rows 101,100,011 have rank three over 𝔽₂, so the point classes are independent in E(F)/2E(F). Since E(F)[2]=0 they give rank at least three. Combining this with the earlier unconditional upper bound dim Sel²(E/F)≤3 proves equality and rank E(F)=3.

`all-selmer-classes.json` gives the signed elliptic sum of the points selected by each binary mask, with bits 1, 2 and 4 indexing G, P₂ and P₄ respectively. For masks 2, 4 and 6 the file additionally gives an actual point on the previously archived pair of quadrics. More explicitly, if δ is the archived representative in the cubic algebra, the three coordinates of z give

    δz² = X−η,       Y = d N(z),       d²=N(δ).

The homogeneous coordinate W is 1. These identities identify the original distinguished torsor and its elliptic projection in the archived numbering.

The Kummer exact sequence now gives Sha(E/F)[2]=0. A nonzero element of any finite 2-power order would yield a nonzero element of order two. Thus Sha(E/F)[2^∞]=0. At every n≥1 the same three generators form a basis of Sel^(2ⁿ)(E/F) through the Kummer map, the group is (ℤ/2ⁿℤ)³, and every locally soluble 2ⁿ-cover of E has an F-point. Their subgroup in E(F) has finite odd index. The index at odd primes is separate from this certificate.

Run `python verify_rank_three.py` with Python 3; it uses no external packages. It checks the rational arithmetic, residue characters, rational elliptic group additions on all eight masks, and the signed cubic-algebra identities for the older torsors. The rank upper bound comes from the pre-existing Gaussian replay. The included `rank-three-verified.json` records the numerical outcome of the direct checks.

The two new points were found by transforming and archimedean-reducing binary-quartic models of the original Selmer coverings. For mask 4, the last place over 151 initially had discriminant valuation 25. Removing the square content and applying a local coordinate change gave valuation 1, reducing the global discriminant norm to 2¹²⁰·19⁶·151⁶. The final point certificate only uses exact coordinates.
