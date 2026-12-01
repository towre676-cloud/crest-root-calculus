# The three verified points form a full Mordell–Weil basis

Use the old integral monic elliptic model E over F=ℚ(i,t), where t⁵−t+1=0. The three explicit points in the companion files have independent masks 1, 2 and 4. They generate Γ, a rank-three subgroup. The already unconditional upper rank bound gives finite index in E(F), The uniform positive lower height bound below also proves E(F)_tors=0.

The exact verification below proves [E(F):Γ]=1. Every inequality used to bound the index is checked using rational or integer arithmetic in verify_full_basis.py. The displayed real-valued height matrix is supplementary numerical information.

## Height normalization

Let h_F(x)=Σᵥ nᵥ log max(1,|x|ᵥ) use the standard absolute values extending ℚ and nᵥ=[Fᵥ:ℚᵥ]. Set H(P)=lim 4⁻ⁿ h_F(x(2ⁿP)). This is the relative canonical height used by PARI ellheight. Its associated bilinear form is (H(P+Q)−H(P−Q))/4. It equals twice the relative Silverman canonical height, and H/10 is the absolute Cremona-normalized height. PARI explicitly documents the factor of two in ellheightmatrix.

Use the invariant local Néron height λᵥ in Silverman's normalization. It satisfies H(P)=2Σᵥ nᵥλᵥ(P). At nonsingular reduction on a minimal integral Weierstrass model it satisfies

λᵥ(P)=½ log max(1,|x(P)|ᵥ)−(1/12)log|Δ|ᵥ.

The formula includes a positive finite discriminant contribution. The complex theta-product expression used below is for this same invariant normalization, so the finite and infinite sums have compatible constants.

The primary source is Silverman, *Advanced Topics in the Arithmetic of Elliptic Curves*, VI.3.4 and VI.4.1. Baker and Petsche, *Global discrepancy and small points on elliptic curves*, §1.3, gives the same complex formula. The official PARI documentation states the global normalization. These references are linked at the end.

## Uniform positive lower bound

The coefficients of the old model are integral, and its discriminant norm is

|N_F/ℚ(Δ)|=2⁴⁰·19⁶·151⁶.

At the two dyadic places, the model is minimal with Kodaira symbol II and Tamagawa number 1. The bad odd places have symbol I₁ and Tamagawa number 1. All other places have good reduction. The verifier checks the discriminant, zero local scaling valuations, and all component-group orders. Thus every local point is in E₀ and the displayed finite height formula applies. For every nonzero P,

2Σᵥ finite nᵥλᵥ(P) ≥ (1/6)log|N(Δ)|
> (40·0.69+6·2.94+6·5)/6=12.54.

The last strict inequalities follow from log 2>0.69, log 19>2.94, log 151>5. The verifier proves these with partial sums of 2atanh((n−1)/(n+1)).

### Bounds on all five complex tori

The exact minimal polynomial of j(E) is

23615200909X⁵ −258677075036160X⁴ +1123808991101583360X³ −2419421343512820449280X² +2581875155668879246622720X −1093190592736783984242982912.

Substitute X=2000Z+2000. The leading coefficient exceeds the sum of the absolute values of the remaining coefficients. Rouché's theorem therefore places every root in |X−2000|<2000, so |σ(j)|<4000 at every embedding.

Choose τ in the modular fundamental domain. Let q=exp(2πiτ), r=|q| and s=−log r. Since Im τ≥√3/2, r≤exp(−π√3)<1/225. The last inequality follows from π>3.14, √3>1.73 and a rational lower Taylor bound on exp(3.14·1.73).

In the standard modular expansions,

E₄(q)=1+240Σₙ≥1 n³qⁿ/(1−qⁿ),
j(q)=E₄(q)³/[q ∏ₙ≥1(1−qⁿ)²⁴].

If r≤1/5000, then

|E₄(q)−1|≤240r(1+4r+r²)/(1−r)⁵<1/20.

Also ∏|1−qⁿ|²⁴ ≤ exp(24r/(1−r)). Thus

|j(q)| ≥ (1−1/20)³r⁻¹exp(−24r/(1−r)) >4000,

where the verifier uses exp(−u)≥1−u at r=1/5000. Each factor in the resulting lower bound is decreasing as r increases on this interval. This contradicts the exact j bound. Hence 1/5000<r<1/225 and

5.4<s<8.52.

The upper inequality uses a rational Taylor check exp(8.52)>5000.

### The archimedean local height

Replace a nonzero elliptic point by its negative if needed and choose its representative z with a=Im z/Im τ in [0,½]. The local height is even. Write u=exp(2πiz), so |u|=rᵃ. The invariant theta formula is

λ(z)=−½B₂(a)log r−log|1−u|−Σₙ≥1 log|(1−qⁿu)(1−qⁿ/u)|,

where B₂(a)=a²−a+1/6. An upper bound on the sum of the two tail logarithms is

Σₙ≥1(rⁿ⁺ᵃ+rⁿ⁻ᵃ)
≤ (r+√r)/(1−r)
< (1/225+1/15)/(1−1/225)=1/14.

Consequently

λ(z)≥s B₂(a)/2−log(1+exp(−sa))−1/14.

The interval [0,½] is divided into [k/20,(k+1)/20] for k=0,...,9. B₂ is decreasing there. For each interval use its right endpoint for B₂ and its left endpoint in the exponential, use s=5.4 when the resulting Bernoulli value is nonnegative and s=8.52 otherwise, and bound log(1+z) from above by its degree-nine alternating Taylor polynomial. To bound z=exp(−5.4a), take the reciprocal of the degree-nine positive Taylor polynomial for exp(5.4a). These are rational bounds. The resulting ten lower bounds all exceed −0.53. The weakest is approximately −0.524934.

There are five complex places, each with local degree two. Therefore

H(P)>12.54+2·10·(−0.53)=1.94>1.9

for every nonzero P in E(F).

## Rigorous upper bounds for the three generator heights

The old Weierstrass equation is Y²=X³+AX²+BX+C. In its integral basis all three coefficients are integral. At each embedding |t|<2, since |t|≥2 would imply |t|⁵>|t|+1, contradicting t⁵=t−1. Thus the original field generator y=t−i satisfies |y|<3. The coefficient polynomial representations give |σ(A)|,|σ(B)|,|σ(C)|<M<10⁹ by the triangle inequality, checked exactly.

The duplication abscissa is

x(2P)=[x⁴−2Bx²−8Cx+B²−4AC]/[4(x³+Ax²+Bx+C)].

After homogeneous degree-four homogenization the coefficient sums are bounded by 1+10M+5M² and 4+12M. Their maximum is less than 2⁷⁰. At finite places the integral coefficients give no positive contribution to this bound. Since the total archimedean degree is 10 and log 2<0.7,

h_F(x(2P))≤4h_F(x(P))+500.

Iterating and using the canonical-height limit gives H(P)≤h_F(x(P))+500/3. Apply it at 8P and divide by 64.

The verifier calculates each exact x(8P) as an algebraic number. For its primitive integer minimal polynomial m of degree d, Landau's bound on the Mahler measure gives h_F(x(8P))≤(10/d) log ||m||₂. The Euclidean coefficient norm is bounded using its exact squared integer norm and a binary bit length, again using log 2<0.7. This proves the strict diagonal upper bounds

H(G)<33, H(P₂)<45, H(P₄)<32.

No floating-point evaluation enters these upper bounds.

## Index bound and saturation

The Mordell–Weil lattice with the H bilinear form has shortest squared length greater than 1.9. In dimension three Hermite's inequality gives the cube of that minimum at most γ₃³Reg(E(F)), with γ₃³=2. Writing I=[E(F):Γ] and using Hadamard's determinant inequality,

I²≤2Reg(Γ)/(1.9)³<2·33·45·32/(1.9)³<120².

The uniform lower bound proves that a nonzero torsion point cannot exist. The independent mod-2 Kummer classes give 2-saturation. For every odd prime ℓ≤119, the script checks three good degree-one reductions whose resulting characters on Γ have rank three modulo ℓ. At each place with group order N, multiply each generator by N/ℓ, verify that the chosen nonzero anchor has order ℓ, and check the discrete-log coefficients by exact point multiplication. A globally ℓ-divisible point has zero image under every such character. A rank-three character matrix therefore proves ℓ-saturation.

Every prime divisor of a possible I<120 is excluded. Hence I=1.

## References

Official PARI height normalization and height matrix.

https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellheight

Baker and Petsche, *Global discrepancy and small points on elliptic curves*, §2.2, equation (10), in the 2005 arXiv version.

https://arxiv.org/pdf/math/0507228

Silverman, *Advanced Topics in the Arithmetic of Elliptic Curves*, Chapter VI.

https://www.math.brown.edu/johsilve/ATAECHome.html

Nguyen and Vallée, *The LLL Algorithm*, chapter on Hermite's constant, including γ₃=2^(1/3).

https://www.ionica.nl/wp-content/uploads/2019/04/the-LLL-Algorithms.pdf
