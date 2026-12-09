# A rational S3 family with a uniform degree-12 square-Jacobian isogeny

**Research theorem and exact certificate — December 9, 2026.** This is a self-contained algebraic extension of the two explicit Crest–Root residual shapes, not a new claim that their rational-point lists are complete. General geometric facts about genus-two split Jacobians and \(X_0(3)\) have substantial prior literature; priority for this parametrization and its use in the current descent is not asserted.

## 1. A three-parameter family

Take
\[
q\in\mathbb Q\setminus\{0,1,-1,3,-3\},\qquad
m,A\in\mathbb Q^\times,
\]
and define the three rational numbers
\[
r_1=mq,\quad r_2=m\frac{q+3}{q-1},\quad
r_3=m\frac{q-3}{q+1}.
\]
The six numbers \(\pm r_i\) are distinct and nonzero, so
\[
C_{q,m,A}:\quad y^2=A\prod_{i=1}^3(z^2-r_i^2)
\]
has a smooth projective genus-two model over \(\mathbb Q\), with six rational Weierstrass points. Write
\[
\begin{aligned}
s(q)&=\frac{q^6+45q^2+18}{(q^2-1)^2},\\
u(q)&=\frac{2q^6+45q^4+81}{(q^2-1)^2},\\
v(q)&=\frac{q^2(q^2-9)^2}{(q^2-1)^2}.
\end{aligned}
\]
Let \(S=m^2s(q)\), \(Q=m^4u(q)\), \(P=m^6v(q)\). These are exactly the elementary symmetric functions of \(r_1^2,r_2^2,r_3^2\).

The two degree-two elliptic quotients, in integral-normalized cubic coordinates, are
\[
\begin{aligned}
E_+:\quad Y^2&=X^3-ASX^2+A^2QX-A^3P,\\
E_-:\quad W^2&=T^3+AQT^2+A^2SPT+A^3P^2.
\end{aligned}
\]
They arise from \((z,y)\mapsto(z^2,y)\) and \((z,y)\mapsto(z^{-2},y/z^3)\), followed by the rational monic normalization. The pulled-back holomorphic differentials are linearly independent. The induced addition and norm maps \(\chi:E_+\times E_-\to J(C)\), \(\psi:J(C)\to E_+\times E_-\) satisfy \(\chi\psi=[2]_J\), \(\psi\chi=[2]\), so \(\chi\) has degree four.

## 2. Rational S3 action for every parameter

The maps
\[
\rho(z,y)=\left(\frac{m(z+3m)}{m-z},
             -\frac{8m^3y}{(m-z)^3}\right),\quad
\sigma(z,y)=(-z,y)
\]
extend to \(\mathbb Q\)-automorphisms of the smooth projective curve, with
\[
\rho^3=\sigma^2=1,\qquad\sigma\rho\sigma=\rho^{-1}.
\]
The essential sextic identity is
\[
(m-z)^6\prod_i\left(\frac{m^2(z+3m)^2}{(m-z)^2}-r_i^2\right)
=64m^6\prod_i(z^2-r_i^2).
\]
This is verified symbolically already for \(m=1\) and an **indeterminate \(q\)**; scale invariance gives every nonzero rational \(m\). The sign of the \(y\)-multiplier ensures that the lift cubes to \(1\), not to the hyperelliptic involution. Together with that independent central involution, these automorphisms exhibit a rational subgroup \(C_2\times S_3\).

## 3. Explicit universal 3-isogeny

Use \(f(X)=X^3-ASX^2+A^2QX-A^3P\) and set
\[
R_+=-3Am^2,\quad
v_+=2f'(R_+),\quad h_+=f(R_+),\quad
\delta_+=Am^2\frac{s(q)+u(q)}{3}.
\]
The four-term division-polynomial identity
\[
3R_+^4-4ASR_+^3+6A^2QR_+^2-12A^3PR_+
 +(4A^4SP-A^4Q^2)=0
\]
holds **identically** in \(\mathbb Q(q,m,A)\). Thus \(\{O,\pm P_+\}\), \(X(P_+)=R_+\), is a Galois-stable order-three subgroup. Vélu's isogeny gives
\[
X_V=X+\frac{v_+}{X-R_+}+\frac{4h_+}{(X-R_+)^2},\quad
Y_V=Y\left(1-\frac{v_+}{(X-R_+)^2}
          -\frac{8h_+}{(X-R_+)^3}\right).
\]
After the **rational** target-coordinate change
\[
\boxed{T=m^2(X_V-\delta_+),\qquad W=m^3Y_V,}
\]
the result lies on the displayed \(E_-\) over the rational function field \(\mathbb Q(q,m,A)\).

To verify without numerical reconstruction, specialize to \(m=A=1\), set \(s=s(q),u=u(q),v=v(q)\), and compute the normalized Vélu coefficients \(a'_4=u-5v_+\) and \(a'_6=-v+4s\,v_+-7(4h_+-3v_+)\). The rational shift \(\delta=(s+u)/3\) gives
\[
3\delta-s=u,\quad
3\delta^2-2s\delta+a'_4=sv,\quad
\delta^3-s\delta^2+a'_4\delta+a'_6=v^2.
\]
The helper \`verify_generic_s3_family.py\` proves these identities symbolically in \(\mathbb Q(q)\); weighted homogeneity extends them to all \(m,A\ne0\). Hence \(\alpha:E_+\to E_-\) has degree exactly three over \(\mathbb Q\).

## 4. The dual 3-isogeny is also explicit

On \(E_-\), let
\[
R_-=\frac{Am^4v(q)}3,\qquad
\delta_-=-Am^4\left(3s(q)+\frac{u(q)}3\right).
\]
This \(R_-\) satisfies the \(E_-\) 3-division polynomial. Apply the same Vélu functions on \(E_-\), obtaining \((T_V,W_V)\), and change coordinates by
\[
\boxed{X=\frac{T_V-\delta_-}{(3m)^2},\qquad
       Y=\frac{W_V}{(3m)^3}.}
\]
The exact three cubic-coefficient identities are checked in \(\mathbb Q(q)\), giving a rational 3-isogeny \(\beta:E_-\to E_+\). Its differential scale is \(3m\), while \(\alpha\) has scale \(1/m\). Both composites have degree nine and differential scale \(+3\). The standard dual-isogeny theorem, or the exact tripling-coordinate replay at the two seeded shapes, gives
\[
\boxed{\beta\alpha=[3]_{E_+},\qquad\alpha\beta=[3]_{E_-}.}
\]
For the general parameter one may also invoke uniqueness of the dual of a separable 3-isogeny and the nonvanishing differentials in characteristic zero; no truncated numerical check enters this conclusion.

## 5. Kernel fields and the modular curve

At \(m=A=1\), the exact kernel ordinate squares are
\[
f(-3)=-16\frac{(q^2+3)^3}{(q^2-1)^2},\quad
g(v(q)/3)=\frac{16q^4(q^2-9)^4(q^2+3)^3}
 {27(q^2-1)^6}.
\]
Consequently, over arbitrary rational \(A,m\), the two cyclic subgroup generators are defined over
\[
\mathbb Q\big(\sqrt{-A(q^2+3)}\big),\qquad
\mathbb Q\big(\sqrt{3A(q^2+3)}\big),
\]
respectively. These characters multiply to the squareclass of \(-3\), as expected from the mod-three cyclotomic determinant. Each subgroup is rational as a Galois-stable set even when its nonzero points are not rational.

The modular parameter is the **square**
\[
t=v(q)=\left(\frac{q(q^2-9)}{q^2-1}\right)^2,
\]
and the exact invariants are
\[
\boxed{j(E_+)=\frac{(t+27)(t+3)^3}{t},\qquad
j(E_-)=\frac{(t+27)(t+243)^3}{t^3}.}
\]
The displayed rational Vélu identities, rather than these \(j\)-formulas alone, certify the \(\mathbb Q\)-isogeny.

## 6. Jacobian square and a six-exponent integral index budget

Define
\[
\Theta:E_+^2\longrightarrow J(C),\quad
(P,Q)\longmapsto\chi(P,\alpha Q).
\]
This is a degree-\(4\cdot3=\boxed{12}\) isogeny over \(\mathbb Q\). Put
\(\Theta'=(\mathrm{id},\beta)\psi:J(C)\to E_+^2\). Then
\[
\boxed{\Theta'\Theta=([2],[6]),\qquad
6J(C)(\mathbb Q)\subseteq\Theta(E_+(\mathbb Q)^2).}
\]
For the containment, if \(\psi(R)=(P,Q)\) then
\[
6R=3\chi(P,Q)=\chi(3P,\alpha\beta Q)=\Theta(3P,\beta Q).
\]
Thus the rational Mordell–Weil image cokernel is finite and **annihilated by six**, uniformly throughout the family. In particular,
\[
\boxed{\operatorname{rank}J(C)(\mathbb Q)=
2\,\operatorname{rank}E_+(\mathbb Q).}
\]
The elliptic curve \(E_+\) is defined over \(\mathbb Q\); any \(\mathbb Q\)-rational elliptic endomorphism acts on its one-dimensional space of invariant differentials by a rational scalar, and this representation is injective in characteristic zero. Consequently \(\operatorname{End}_{\mathbb Q}^0(E_+)=\mathbb Q\), so \(\operatorname{End}_{\mathbb Q}^0(J(C))\simeq M_2(\mathbb Q)\). The arithmetic index of \(\Theta(E_+(\mathbb Q)^2)\) in the full Jacobian Mordell–Weil group remains unspecified, but it divides \(\#J(\mathbb Q)/6J(\mathbb Q)\) and has no prime divisors other than 2 and 3.

This is useful for a synchronized Mordell–Weil sieve: a single certified elliptic basis, a finite 3-isogeny coset set and a bounded 2-/3-saturation step control both quotient factors. **It does not prove the original residual rational-point lists complete.** A certified basis, global finite-level sieve and local uniqueness still have to be supplied.

## 7. Concrete Crest–Root examples and replay

The earlier residual twists correspond to \(q=13,m=21\), with roots \((273,28,15)\), and \(q=23,m=66\), with roots \((1518,78,55)\). Their twist parameters are \(A=-85,330,2210\). The kernel characters reduce to \(-43A\) and \(-133A\) after removing the square factor four.

Run
\`\`\`sh
python research/residual-elliptic-pair/verify_generic_s3_family.py
python research/residual-elliptic-pair/verify_uniform_three_isogeny.py
python research/residual-elliptic-pair/verify_dual_three_isogeny.py
python research/residual-elliptic-pair/verify_three_isogeny.py
python research/residual-elliptic-pair/verify.py
\`\`\`
The generic verifier uses exact rational-function identities in the **symbolic parameter** \(q\); the other checks replay the two pinned shapes, dual compositions and all three original curves. Python 3 and SymPy are required for the generic and 3-isogeny checks. This is a complete proof of the stated *isogeny family and index exponent*, not a complete classification of its rational points or of all genus-two curves with \(S_3\)-symmetry.
