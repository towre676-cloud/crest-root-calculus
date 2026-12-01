# Dickson curves over the eighth cyclotomic field and its quadratic subfields

Let D₀=2, D₁=s and Dₙ₊₁=sDₙ−Dₙ₋₁. Write Cₖ for the smooth projective curve
w²=(s²−4)Dₖ(s). The parameter k is any integer ≥2. Its genus is ⌊(k+1)/2⌋. The odd-degree model has one rational point at infinity. The even-degree model is monic and has two.

## Exact point counts

| k | ℚ | ℚ(i) | ℚ(√2) | ℚ(√−2) | ℚ(ζ₈) |
|---|---:|---:|---:|---:|---:|
| odd | 4 | 4 | 4 | 4 | 4 |
| 2 or 6 modulo 8 | 4 | 4 | 8 | 4 | 8 |
| 4 modulo 8 | 4 | 4 | 8 | 6 | 10 |
| 0 modulo 8 | 4 | 4 | 4 | 6 | 10 |

The rational column recovers the count in the project paper *Finite descent levels and marked Pryms*, pp. 3–4. All three quadratic columns follow by field intersection from the quartic column and explicit coordinates below.

Let L=ℚ(ζ₈), put r=√2 and take i=ζ₈². At odd k the points are infinity and (−2,0),(0,0),(2,0). At even k include both points at infinity and (±2,0), then add these points in L:

| k modulo 8 | s=0 | s=±√2 |
|---|---|---|
| 2 or 6 | w=±2√2 | w=0 |
| 4 | w=±2i√2 | w=±2 |
| 0 | w=±2i√2 | w=±2i |

Each ± is independent. Thus in L, for every k, the largest absolute logarithmic height h(s) is log 2. The maximum affine projective height h([1:s:w]) is log 2 at odd k and log(2√2) at even k. The embedding and the affine chart are part of this height statement.

## The elliptic target and its full torsion

If s=z+z⁻¹, induction gives Dₖ(s)=zᵏ+z⁻ᵏ and Dₖ(s)²−4=(s²−4)Uₖ₋₁(s)² with Uₖ₋₁=(zᵏ−z⁻ᵏ)/(z−z⁻¹) a polynomial. Therefore (T,V)=(Dₖ(s),Uₖ₋₁(s)w) satisfies V²=T³−4T. Dₖ has k distinct roots, none ±2, as the root-of-unity formula shows. Thus the affine model is smooth, and its ordinary projective normalization adds precisely the points at infinity already counted.

Write Eₙ for y²=x³−n²x. The four character spaces of E₂(L)⊗ℚ have the ranks of the twists of E₂ by 1,−1,2,−2. The first two are E₂. The latter two are E₄≃E₁ via (x,y)=(4x′,8y′).

Here are short rank certificates. In rational two-isogeny descent the sizes of the squareclass images for y²=x³+bx and y²=x³−4bx multiply to 4·2ʳ. The images are represented by signed squarefree divisors of b and −4b respectively. For E₁ the two sizes are at most 2 and 2: on E₁ the only possibilities are ±1, and on the dual y²=x³+4x the only possibilities are 1,2 since x≥0. For E₂ the first image has at most four classes ±1,±2. On its dual y²=x³+16x the only possible nontrivial class is 2. It requires a primitive integral solution N²=2U⁴+8V⁴. The right side has 2-adic valuation 1 when U is odd, and 3 when U is even and V odd. Hence the second image is trivial. Both ranks are zero, unconditionally. The character decomposition follows by averaging the four Galois actions on E₂(L)⊗ℚ.

The group E₂[4] is defined over L. To see this directly, for the three roots e=0,2,−2 write the others as f,g. Take a,b in L with a²=e−f, b²=e−g. They exist because L contains i, √2 and 2. The point (e+ab,ab(a+b)) doubles to (e,0); change one square-root sign to get e−ab, and negate the ordinate to get the negatives. This constructs twelve order-four points in addition to E₂[2]. The primes 17 and 41 split in L and have good reduction counts 16 and 32. Prime-to-residue-characteristic torsion injects at each; together they imply that the order of the torsion subgroup divides 16. Consequently E₂(L)=E₂[4]. Its distinct finite abscissae are
0, ±2, ±2i, and ε2+δ2√2 for ε,δ∈{−1,1}.

## All sufficiently large degrees

In each complex embedding, these abscissae have absolute value <5. Since Z=zᵏ satisfies Z+Z⁻¹=T, we have 1/6<|Z|<6. Thus for k≥6 the larger of |z| and |z|⁻¹ is less than 6^(1/6)<11/8. It follows that |Im(s)|<11/8−8/11<1/√2 and |s|<11/8+8/11<1+√2 at every embedding.

Because T is integral and Dₖ is monic, s is integral. In ℤ[ζ₈] write s=a+bζ₈+ci+dζ₈³. Its possible imaginary parts under the embeddings include c+(b+d)/√2 and c−(b+d)/√2 up to sign. Their common bound <1/√2 forces c=0 and b+d=0. Therefore s=a+b√2, and the bound on both real embeddings leaves just 0, ±1, ±2, ±√2. At s=±1 the value of w² is one of ±3,±6, all nonsquares in L: the quadratic subfields are exactly ℚ(i),ℚ(√2),ℚ(√−2). At s=±√2 and odd k the value T is ±√2, outside the finite elliptic list. At even k, Dₖ(±√2) follows from ζ₈+ζ₈⁻¹=√2 and Dₖ(0)=iᵏ+i⁻ᵏ. Substitution gives the displayed table.

## The small degrees

For every k≥2 each complex embedding has |s|<√6+1/√6<3 and |w|²≤(|s|²+4)|T|<65. Both coordinates are integral. For an element u=Σuⱼζ₈ʲ of ℤ[ζ₈], orthogonality of the four odd powers of ζ₈ expresses uⱼ as one fourth of the sum of its four conjugates weighted by complex numbers of modulus 1. Hence each |uⱼ| is at most the largest conjugate modulus. It suffices to check 5⁴ abscissae with coefficients in [−2,2] and 17⁴ ordinates with coefficients in [−8,8]. The accompanying standard-library verifier performs this exact check in ℤ[t]/(t⁴+1) at k=2,3,4,5, and compares the individual point sets with the formulas. Their counts, including infinity, are 8,4,10,4.

## A finite set of exceptional exponents over a general rank-zero field

Let K be any number field of degree d for which the rank-zero group E₂(K) has been certified. Its finite set of affine abscissae A is the only elliptic input. The list of affine coordinates on Cₖ(K) is periodic in k outside an effectively computed finite set of exponents. Ordinary number-field unit computations give the exceptions directly.

For each T∈A take the two roots Z of Z²−TZ+1. A candidate s=z+z⁻¹ must have zᵏ=Z for one of them. Put F=K(Z). If Z is not a root of unity, every such z with s∈K already belongs to F. In fact [K(z):K]≤2 and Z∈K(z). If Z∉K this gives K(z)=K(Z). If Z∈K and z∉K, the nontrivial automorphism of K(z)/K sends z to its reciprocal; it fixes Z and forces Z=Z⁻¹, a contradiction.

Let S be the finite primes of F at which Z is not a unit. In a certified basis of the S-unit group of F, write Z=η u₁ᵉ¹⋯uᵣᵉʳ, with η in the finite group μ(F) and uᵢ generating the free part. Since Z is nontorsion, g= gcd(|e₁|,…,|eᵣ|) is positive. From zᵏ=Z one gets v(z)=0 outside S. In the same S-unit coordinates the exact power test is then k∣g and η∈μ(F)ᵏ. When both tests pass, all roots are the torsion roots of η times the product of the uᵢ to exponents eᵢ/k. Retain roots for which s=z+z⁻¹ is in K and (s²−4)T is a square in K. This produces all exceptional coordinate pairs. The integer g is independent of the chosen basis of the free quotient, being the largest positive integer dividing the image of Z in that lattice. Primes of nonzero valuation can often shorten the work, since each v(Z) must be divisible by k.

For a torsion Z, z also has finite order. Its degree over ℚ is at most 2d, so its order n satisfies φ(n)≤2d and n≤8d²; the elementary inequality φ(n)²/n≥1/2 follows from the prime-power product. Enumerate these n and the traces s of their primitive nth roots which lie in K. Test (s²−4)Dₖ(s) for squareness in K. These coordinate pairs repeat with period dividing lcm{n:φ(n)≤2d}, which is even and hence covers the parity at infinity as well. Thus the only indices requiring supplementary noncyclotomic fibres are among the divisors of finitely many explicit g. Any k exceeding all those g uses the periodic formula alone. Full S-unit bases can be computed by certified number-field ideal/class/unit algorithms. The family-specific map to E₂ and its finite K-point list remain hypotheses.

**An explicit unit test.** Take K=ℚ(ζ₈) and the actual torsion abscissa T=2i. One possible Z is i(1+√2), the other its reciprocal. Both already belong to K and are units. Norm to ℚ(√2) sends Z to (1+√2)². The unit group of ℤ[√2] is generated by −1 and ε=1+√2: among units u>1 at the chosen real embedding, the other embedding has absolute value 1/u, and there is no unit strictly between 1 and ε (check a+b√2 with |b|≤1 using these two inequalities); division by ε then proves the assertion. For zᵏ=Z its norm gives k∣2. Since i=ζ₈², a square root of Z would give a square root of 1+√2 in K. An element of ℚ(√2) which is square in ℚ(√2,i) must be square or negative square in the real subfield, by equating the imaginary part of (a+bi)² to zero. The two real embeddings of 1+√2 have opposite signs. Thus k=2 fails also, and T=2i produces no point at any k≥2. Conjugation gives the same result for T=−2i.

## A height-only bound for the same reduction

Let K be a number field of degree d over which E₂ has rank zero, with a certified finite abscissa list A. One can also give a much larger uniform cutoff using only the heights of the abscissae and the degree d, without computing S-unit bases.

Here is one explicit bound. Put D=2d, N=D(2·4ᴰ+1)ᴰ⁺¹. Select a positive integer m such that max over T∈A of (h(T)+log 2) is at most m log 2. For instance, use the primitive integral minimal polynomials of the T, since their Mahler measures are bounded by their coefficient 1-norms. For any affine K-point, choose z with z+z⁻¹=s. Its degree is at most D. At archimedean places max(1,|zᵏ|)≤2 max(1,|T|); at finite places the factor 2 may be dropped. The normalized absolute height consequently satisfies k h(z)=h(zᵏ)≤h(T)+log 2.

Every nonzero algebraic number α of degree ≤D which is not a root of unity has h(α)>log 2/(N+1). Indeed, if h(α) were smaller or equal, the first N+1 positive powers would be distinct algebraic numbers of degree ≤D and height ≤log 2. The primitive integral minimal polynomial of any such number of degree n has coefficients bounded by 2ⁿ exp(n h)≤4ᴰ, by the elementary symmetric functions and the product formula. There are at most (2·4ᴰ+1)ᴰ⁺¹ possible integer coefficient vectors (zero-pad to degree D), each nonzero polynomial contributing at most D roots. This contradicts the N+1 distinct powers.

For every k≥m(N+1), z must therefore be a root of unity. If its order is n, φ(n)≤D and n≤2D², since φ(n)²/n≥1/2 by its prime-power product. Enumerate these orders, keep s=z+z⁻¹ belonging to K, and test in K whether (s²−4)Dₖ(s) is a square. The full list, including the parity dependence at infinity, repeats with period dividing lcm{n: φ(n)≤D}; this lcm is even. Below the cutoff, factor Dₖ(s)−T over K for the finitely many T and test the resulting ordinates. This proves termination over all k for the displayed family with the stated rank certificate. The bound is deliberately coarse. The quartic classification above has its exact pattern already at k=2. The family-specific elliptic map and the finite abscissa list are essential inputs to this proof.

## Reproduction

Run `python3 verify_dickson_fields.py` using Python 3.8 or later. The verifier uses integer arithmetic for the small-degree exhaustive search, torsion abscissae, finite-field counts and the inequalities in the large-degree proof. The rank and general periodicity arguments above are mathematical proofs.
