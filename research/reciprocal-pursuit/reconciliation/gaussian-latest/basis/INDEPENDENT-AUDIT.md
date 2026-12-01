# Independent audit of the full Mordell–Weil index

The verifier `rank-next-points/verify_full_basis.py` was rerun independently and its mathematical inequalities checked against the discriminant-normalized local height formula. The independent result is saved as `independent-full-basis.json`.

Use the relative x-coordinate canonical height

    Ĥ(P) = lim 4⁻ⁿ h_F(x([2ⁿ]P)) = 2 Σ_v n_v λ_v(P).

This is the PARI/Cremona normalization for `ellheight` over F. The factor 2 converts from the local Silverman normalization. At each of the five complex places n_v=2. Both factors are essential to the archimedean contribution. PARI documents the relative field-degree and factor-two conventions under `ellheight` and `ellheightmatrix`. [PARI elliptic-curve reference](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html)

Every local reduction row has Tamagawa number 1 and a minimal change-of-variables scale of valuation zero. Thus every local rational point belongs to the nonsingular-reduction subgroup on a minimal model. Its finite local height is at least ord_v(Δ)log|k_v|/12, with the valuations weighted in the global sum. The finite contribution to Ĥ is at least log(2⁴⁰·19⁶·151⁶)/6.

The normalized complex height is the Bernoulli and infinite-product expression. The formula is given in Silverman's 2024 lecture notes, equation (7.8). Its discriminant normalization agrees with the finite formula above. [Silverman, Canonical Heights on Abelian Varieties](https://swc-math.github.io/aws/2024/2024SilvermanNotes.pdf)

The exact coefficient check on the minimal polynomial of j proves |j−2000|<2000 at every embedding by Rouché's theorem. The modular E₄ series and discriminant product show that a fundamental nome with |q|≤1/5000 would force |j|>4000. Also |q|≤exp(−π√3)<1/225. Write s=−log|q|, so 5.4<s<8.52, and choose the elliptic parameter by inversion so a=log|u|/log|q| lies in [0,1/2].

In each of the ten intervals [k/20,(k+1)/20], the Bernoulli polynomial is decreasing. The lower bound uses its value at the right endpoint and the endpoint 5.4 or 8.52 for s according to its sign. The upper bound for log(1+exp(−sa)) uses the reciprocal of a positive Taylor polynomial of exp(5.4a), followed by the odd nine-term Taylor upper bound for log(1+z). The remaining product is bounded above by

    (|q|+√|q|)/(1−|q|) < 1/14.

The resulting interval bounds are all greater than −0.53. Consequently Ĥ(P)>1.94>1.9 for every nonidentity rational point. This lower bound itself also excludes nonzero rational torsion.

For the upper bound the integral duplication map has homogeneous numerator coefficient sum at most 1+10M+5M² and denominator coefficient sum at most 4+12M whenever all three cubic coefficients have absolute value at most M. The verifier bounds M at every embedding using |y|<3, where y=t−i. At finite places the coefficients are integral. Summing therefore gives h_F(x(2P))≤4h_F(x(P))+500. Telescoping yields

    Ĥ(P) ≤ (h_F(x(8P))+500/3)/64.

For each of the three specified generators, the exact primitive minimal polynomial of x(8P), Landau's Mahler-measure bound by the Euclidean coefficient norm, and log 2<0.7 give the displayed diagonal bounds 33,45,32. No floating-point height estimate enters the final inequality.

Hermite's constant in dimension three satisfies γ₃³=2. If I is the index of the displayed subgroup, its regulator is I² times the full regulator. The shortest nonzero squared length exceeds 1.9. The Gram determinant of the displayed subgroup is bounded above by 33·45·32. Thus

    I² < 2·33·45·32 / 1.9³ < 120².

The exact finite-group rows exclude ℓ-divisibility for every odd prime ℓ≤119, while the earlier squareclass check handles 2. Multiplication by #E(k)/ℓ annihilates every ℓ-multiple, including when ℓ² divides #E(k). Each nonzero anchor in the certificate has order ℓ; the three independent character rows therefore suffice. The proof establishes I=1.
