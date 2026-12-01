# Crest–Root: Reciprocal height and isogeny geometry

**An exact rank-one height certificate, and eighteen points over the eighth cyclotomic field.**

This chapter applies the classical Manin–Dem'janenko principle to the two reciprocal elliptic quotients of the fixed sextic. The explicit constants, small split-prime replay and degree-four diagonal certificate give an independent proof of a specific field count. No claim of literature priority or novelty of the count is made. The general effective Mordell problem remains open.

## Theorem 1 — a uniform rank-one height bound

Let K be any number field, L=K(i), d=[L:Q], C:y²=x⁶−1 and E:v²=u³−1. Use absolute logarithmic Weil heights and the convention 2 hhat(P)=lim 4^(−n) h(u(2^n P)), with u(O)=∞. If rank E(L)≤1, put

    M=32^d; N=d²(2M+1)^(d+1); W=N+1.
    B(K,C)=2W²+3.

Every finite x-coordinate of C(K) satisfies h(x)<B(K,C). In rank zero, the much smaller bound h(x)≤log(132)/6 holds. Thus, under the stated rank condition, there is a terminating algorithm: enumerate minimal polynomials of degree at most [K:Q] with the coefficient bound supplied by B, take roots in K, test whether x⁶−1 is a square in K, and append the two points at infinity. Rank certification is a separate task. This is an effective result for the specified family of inputs, not a universal algorithm for arbitrary curves.

### Proof: reciprocal elliptic maps

For x≠0, P=(x²,y), Q=(x^(−2),iy/x³) are on E. They extend as morphisms of smooth projective curves; at zero and infinity one abscissa is infinity and the other is zero. Their pulled-back differentials dx*x/y and i dx/y are independent (up to a nonzero constant depending on convention). h(u(P))=h(u(Q))=2h(x) at every finite nonzero x.

For homogeneous coordinates [X:Z] set

    U=X⁴+8XZ³, V=4Z(X³−Z³).
    (36X³−32Z³)U−64XZ²V=36X⁷.
    4X²ZU+(−X³−9Z³)V=36Z⁷.

The map [U:V] is elliptic duplication on abscissae, including infinity. The identities imply no common zero. For a place v, let M_v=max(|X|_v,|Z|_v), R_v=max(|U|_v,|V|_v). At archimedean places R_v≤9 M_v⁴ and |36|_v M_v⁷≤132 M_v³ R_v. At finite places integral coefficients give R_v≤M_v⁴ and |36|_v M_v⁷≤M_v³ R_v. Summation with the product formula gives

    4h(u)−log132 ≤ h(D(u)) ≤ 4h(u)+log9.

Telescoping the duplication sequence gives |h(u(P))−2 hhat(P)|≤c, where c=log(132)/3<5/3. Thus |hhat(P)−hhat(Q)|≤c. In rank zero this directly gives the claimed bound.

In rank one write P=nG+T₁ and Q=mG+T₂ in the full free lattice and η=hhat(G)>0. Then η|n²−m²|≤c. If |n|≠|m|, put H=max(|n|,|m|); |n²−m²|≥2H−1. Hence H≤(c/η+1)/2, η≤c, and

    h(x) ≤ ηH²+c/2 ≤ c²/(4η)+5c/4.

This is valid without assuming that any given known point generates the group.

### Proof: the diagonal cannot escape

If |n|=|m|, P+Q or P−Q is torsion. Direct addition and substitution of y²=x⁶−1 give u(P+Q)=R(x), u(P−Q)=R(−x), where

    R=N/D, N=−2iX³Z−3X²Z²+2iXZ³, D=(X²−Z²)(X−iZ)².
    A=−6X³+4iX²Z+5XZ²−4iZ³
    B=3X³−6iX²Z−8XZ²
    A'=4iX³+5X²Z−4iXZ²−6Z³
    B'=−8X²Z+6iXZ²+3Z³
    AN+BD=3X⁷; A'N+B'D=3Z⁷.

The homogeneous identity removes the apparent exceptional denominators of the affine addition law. By the same local argument (the maximum combined archimedean coefficient sum is 36), h(R(x))≥4h(x)−log36. Torsion gives h(R(±x))≤c, so h(x)≤(c+log36)/4<1.304. Zero and infinity are dealt with directly.

### Proof: remove dependence on an unknown generator

For any non-torsion S∈E(L), suppose hhat(S)≤1/(2W²). Then the W distinct abscissae u(jS), 1≤j≤W, have h≤c+1. Distinctness follows from u(jS)=u(kS) implying jS=±kS. The primitive minimal polynomial of an algebraic number of degree e≤d and height ≤c+1 has coefficients at most 2^e exp(e(c+1))<32^d. There are at most N=d²(2M+1)^(d+1) such roots: bound the number of coefficient vectors for each of at most d possible degrees, and multiply by d roots. This contradicts W=N+1. Therefore η>1/(2W²). Combining with c<2 yields h(x)<2W²+3 in the off-diagonal branch, and the other branches satisfy this as well. This very large bound is computable from the field degree alone. It is not advertised as practical.

## Theorem 2 — eighteen points over Q(i,√2)

Let K=Q(i,√2), the eighth cyclotomic field. Then C(K) consists of the two infinities and these sixteen affine points (signs independent):

| x | y | number |
|---|---|---:|
| 0 | ±i | 2 |
| ±1 | 0 | 2 |
| ±i | ±i√2 | 4 |
| ±i√2 | ±3i | 4 |
| ±i/√2 | ±3i√2/4 | 4 |

### Rank certificate

Write E_d:y²=X³−d³ for d=1,−1,2,−2. Translate X=w+d to the model y²=w³+aw²+bw with a=3d,b=3d². Its standard 2-isogenous curve has a'=−6d,b'=−3d². The standard rational 2-isogeny descent map takes nonzero w to its squareclass and (0,0) to b. Its image is contained in the signed squarefree divisors b₁ of b. A class in the image gives the primitive homogeneous equation N²=b₁m⁴+a m²e²+(b/b₁)e⁴. Test all pairs primitive at 2 modulo 32 and at 3 modulo 27. Negative classes for the original curve are excluded by the real sign (a²−4b<0). The exact surviving classes are

| d | original image | dual image | rank |
|---|---|---|---:|
| 1 | 1,3 | 1,−3 | 0 |
| −1 | 1,3 | 1,−3 | 0 |
| 2 | 1,3 | 1,−3 | 0 |
| −2 | 1,3 | 1,−3,−2,6 | 1 |

Each survivor is realized by the identity, rational 2-torsion, or (for d=−2 on the dual) the point (−2,8) and multiplication of squareclasses. The standard formula 2^r=|im α||im α'|/4 therefore gives the four ranks without analytic assumptions. The biquadratic character decomposition gives rank E(K)=1 in the character of √−2.

At the good split primes 17 and 41, #E(F_p)=18,42. Prime-to-residue-characteristic torsion injects into reduction, so |E(K)_tors| divides 6. The six points O, (1,0), (0,±i), (−2,±3i) realize the bound: (0,i) has order three, (1,0) order two. Index these in exactly that order (positive sign before negative).

### Primitive twist generator, with no saturation assumption

Untwist the rational point (1,3) of E_(−2) to G₀=(−1/2,3i√2/4) on E(K). It has 5/16<hhat(G₀)<2/5: four exact duplications of its abscissa give a reduced rational number whose maximum numerator/denominator has bit length 241. Using 0.69<log 2<0.70 and c<5/3 in the height certificate proves these rational bounds. For any non-torsion point in the rational twist subgroup, if its canonical height were ≤1/10 then its rational untwisted abscissa u would satisfy h(u)≤c+1/5<log7. Enumerate |numerator|, denominator≤6 and test −2(u³−1) square in Q. The only possibilities are −1,−1/2,1. The first two have the same bit-length lower bound after four duplications, and the third is torsion. Infinity is torsion too. Thus every non-torsion point in this twist has height >1/10. An index of at least two for G₀ in the rank-one rational twist would imply a generator of height <(2/5)/4=1/10. Contradiction. G₀ is primitive in the rational twist, not necessarily in E(K).

### Trace coefficients and finite sieve

Let χ be the Galois character of √−2. The weighted trace ∑σ χ(σ)σ(P) lies exactly in the χ-eigensubgroup and hence corresponds to a rational point on E_(−2). On the free quotient of E(K) the weighted trace equals multiplication by 4, since the rank-one representation has character χ. Consequently [4]P=kG₀+T, [4]Q=lG₀+T' for some integers k,l and rational torsion over K. No full-group saturation is assumed. Then

    |k²−l²| ≤ 16c/hhat(G₀) < 86.

Taking absolute values of k,l is allowed when testing abscissae; sign changes absorb into torsion. If k≠l after this normalization, 2max(k,l)−1≤85, so 0≤k,l≤43. There are exactly 7,488 labels (k,t,l,t') satisfying these restrictions. At each of the primes 17,41,73, test every one of the four embeddings of K into the residue field. Enumerate every reduced point of C, including infinity and x=0, and retain a label only if the abscissa pair of (kG₀+T_t,lG₀+T_t') matches the abscissa pair of ([4]P,[4]Q) for a point on the reduced curve. The replay produces counts 102,6,4 and the remaining labels

    (0,2,4,0), (0,3,4,0), (4,0,0,2), (4,0,0,3).

In the first two labels P is torsion (since 4P is torsion); in the other two Q is torsion. The torsion abscissa possibilities are infinity,0,1,−2. An infinite or zero original x is already known; x²=1 gives torsion in both quotients; the remaining value x²=−2 or x^(−2)=−2 gives x=±i√2 or ±i/√2. Direct substitution supplies the listed ordinates. This is exhaustive for the off-diagonal case.

### Exact diagonal closure

If the trace coefficients have equal absolute value, one of P+Q or P−Q is torsion, so R(x) or R(−x) has value ∞,0,1,−2. For R=∞ the finite roots of D are ±1,i. For R=0, set x=iz: N=−z(2z²−3z+2). The quadratic has discriminant −7, so only z=0 lies in K. For R=1 the polynomial is −(x⁴+x²+1), requiring √−3. For R=−2, x=iz gives 2z⁴−6z³+7z²−6z+2=0, implying 2(z+1/z)²−6(z+1/z)+3=0 and thus √3. The three quadratic subfields of K are Q(i),Q(√2),Q(√−2); none contains √−7,√−3 or √3. Allowing x→−x leaves only x=0,±1,±i and infinity. Verify the ordinates by substitution. Together with the off-diagonal list, there are sixteen affine points and two infinities. □

## Isogeny certificate algebra

For an elliptic isogeny φ:E→E' of degree d and its dual, the endomorphism of E×E' with block matrix [[1,−φ̂],[φ,1]] has adjoint product [d+1]I for the product polarization, by φ̂φ=φφ̂=[d] on the respective factors. Its kernel is the graph q↦φ̂q for q∈E'[d+1]; in characteristic zero its degree is (d+1)². A certificate stores the maps, source/target fields, polarization, kernel and adjoint identities, rather than only large expanded equations. Composition can be verified by multiplying these morphism matrices. This is standard isogeny algebra, proposed here as a reusable Crest–Root representation. It does not by itself imply a rational-point height bound.

For x⁶−1, the six roots are powers of ζ₆. All 15 pairings into three unordered pairs define geometric maximal isotropic subgroups of J[2]. For each pairing form three monic quadratics; determinant of their three coefficient vectors vanishes for precisely four pairings. By the standard Richelot criterion those four targets are geometrically decomposable; eleven are genus-two Jacobians. Galois conjugation k↦−k fixes three pairings, two of them split. Exact enumeration is included in replay.py. This establishes a local graph benchmark, not an assertion of graph novelty or new characteristic-zero isogeny classification.

## The boundary of the universal approach

A fixed abelian variety A has only finitely many geometric isomorphism classes of targets of isogenies of degree≤D: each kernel of size n≤D is a subgroup of A[n], so there are finitely many and each determines A/H. The same applies to bounded-depth walks with bounded edge degrees. Thus a bounded graph of the *fixed* Jacobian cannot encode a nonconstant algebraic point-dependent moduli family. It can still improve descent and certificates. A universal height strategy needs varying auxiliary fibers and a height-transfer mechanism.

Fan–von Känel (2025), §8, give a birational plane chart into the compactified Hilbert modular icosahedral surface σ₂=σ₄=0. Their effective theorem requires nondegeneracy (avoidance of the five cusp points). A concrete negative control for the natural plane models: take the published degree-12 map τ defined using t₀=(y−z)(xy+xz−z²), t₁=xz²+yz²−x²y−z³, t₂=x(z²−y²−xz), t₃=z(yz−xz+x²−y²), with τ_j=−(∏_{k≠j}t_k)∑t_k for j=0,...,3 and τ₄=∏t_k. The sextic y²z⁴=x⁶−z⁶ contains [0:i:1], and the quintic y²z³=x⁵−xz⁴+z⁵ contains [0:−1:1]. In each case τ is defined and maps the point to e₂=[0:0:1:0:0]. The curve is not contained in the contracted locus (the chart is birational on a dense open and these irreducible plane curves have degree 5 or 6). Thus the closure meets a cusp, and neither natural plane model passes this particular chart criterion. A different birational model might pass; this is not a universal impossibility result.

### Research register

| Target | Status |
|---|---|
| Explicit reciprocal canonical height gap | Proved |
| Diagonal escape bound | Proved |
| Effective height for sextic over fields with elliptic rank≤1 | Proved under stated rank hypothesis; explicit field-degree bound |
| E over Q(ζ₈) rank and torsion | Certified by rational 2-isogeny descent and reductions |
| C(Q(ζ₈)) | Exact 18-point list, independently replayable |
| One-step Richelot kernels | Exact finite census |
| Natural plane-chart nondegeneracy | Refuted for these two charts, not for all birational models |
| Arbitrary point-dependent auxiliary abelian families of controlled bad reduction, suitable GL₂-type/CM and conjugate isogenies | Open |
| General effective Mordell | Open |

### Sources and standard tools

- Arpin–Martindale, 2026 Arizona Winter School notes: https://swc-math.github.io/aws/2026/2026ArpinMartindaleNotes.pdf (Richelot, theta, higher-dimensional isogenies).
- Fan–von Känel, Rational points and rational moduli spaces, https://arxiv.org/abs/2501.17155 (especially §§7–10; criterion and explicit chart, not an arbitrary-curve theorem).
- von Känel–Kret, Integral points on coarse Hilbert moduli schemes, https://arxiv.org/abs/2307.06944 (effective Shafarevich for specified CM and GL₂-type cases).
- Alpöge, Modularity and effective Mordell I, https://arxiv.org/abs/2109.07917 (specified totally real fields).
- Checcoli–Veneziano–Viada, On the explicit Torsion Anomalous Conjecture, and related effective Manin–Dem'janenko literature; see Fan–von Känel §10 for references. The rank-versus-independent-maps principle is classical; the present application specializes it.
- Standard 2-isogeny descent and canonical-height identities in Silverman–Tate, Rational Points on Elliptic Curves. The finite proof replay implements the local squareclass exclusions and all polynomial checks directly.

## Reproduce

From this directory: `python -m pip install sympy` and `python replay.py`. The proof uses classical theorems of elliptic curves; the script checks the exact finite and algebraic steps, not a formal proof assistant kernel. `sieve.py` implements finite group law and reduction. `illustrated.html` presents the geometric companion; it is an offline self-contained chapter, not an assertion that the public Site has changed.
