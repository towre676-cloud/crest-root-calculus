# Appendix A. Exact Bézout certificates {#bezout-appendix}

This appendix reproduces the algebraic certificates from the [audited reciprocal-height package](https://github.com/towre676-cloud/crest-root-calculus/blob/main/research/isogeny-height-certificates/README.md) and gives the local-to-global argument used in Part I. It makes the constants \(c=\log(132)/3\) and \(d=\log36\) explicit without requiring a separate document.

## A.1 Height convention

For a number field \(L\), use absolute values \(|\cdot|_v\) with weights \(n_v=[L_v:\mathbb Q_v]/[L:\mathbb Q]\), normalized so that the product formula is \(\sum_v n_v\log|a|_v=0\). Write

\[
h([X:Z])=\sum_v n_v\log\max\{|X|_v,|Z|_v\}.
\]

The expression is invariant under common nonzero scaling and field extension. In particular \(h(\infty)=0\), \(h(x^{-1})=h(x)\), and \(h(x^2)=2h(x)\). On \(E:v^2=u^3-1\), put \(u(O)=\infty\) and use the canonical-height normalization

\[
\widehat h(R)=\frac12\lim_{n\to\infty}4^{-n}h\bigl(u([2^n]R)\bigr).
\]

The quadratic form \(\widehat h\) is positive definite on the real Mordell-Weil space, with torsion sent to zero.

## A.2 Duplication and its global comparison

For projective abscissa coordinates \([X:Z]\), set

\[
U=X^4+8XZ^3,\qquad V=4Z(X^3-Z^3).
\]

The induced map \([X:Z]\mapsto[U:V]\) is elliptic duplication on abscissae. The following identities hold in \(\mathbb Z[X,Z]\):

\[
\begin{aligned}
(36X^3-32Z^3)U-64XZ^2V&=36X^7,\\
4X^2ZU+(-X^3-9Z^3)V&=36Z^7.
\end{aligned}
\]

In characteristic zero these identities imply that \(U,V\) have no common projective zero, so the degree-four map is everywhere defined. Put

\[
M_v=\max\{|X|_v,|Z|_v\},\qquad
R_v=\max\{|U|_v,|V|_v\}.
\]

At an archimedean place, the coefficient sums give

\[
R_v\le9M_v^4,\qquad |36|_vM_v^7\le132M_v^3R_v.
\]

At a finite place, the ultrametric inequality and integral coefficients give

\[
R_v\le M_v^4,\qquad |36|_vM_v^7\le M_v^3R_v.
\]

Take logarithms, sum with weights \(n_v\), and use the product formula for \(36\). Since the archimedean weights sum to one, the result is

\[
4h([X:Z])-\log132\le h([U:V])\le4h([X:Z])+\log9.
\]

Let \(a_n=h(u([2^n]R))\). The inequality implies \(|a_{n+1}-4a_n|\le\log132\). Thus

\[
\left|4^{-N}a_N-a_0\right|
\le\sum_{n=0}^{N-1}4^{-n-1}\log132
\le\frac{\log132}{3}.
\]

Passing to the limit proves the exact comparison used in Part I:

\[
\boxed{|h(u(R))-2\widehat h(R)|\le\log132/3.}
\]

## A.3 The two addition maps

Over a number field containing \(i\), define homogeneous forms

\[
\begin{aligned}
N&=-2iX^3Z-3X^2Z^2+2iXZ^3,\\
D&=(X^2-Z^2)(X-iZ)^2,\\
A&=-6X^3+4iX^2Z+5XZ^2-4iZ^3,\\
B&=3X^3-6iX^2Z-8XZ^2,\\
A'&=4iX^3+5X^2Z-4iXZ^2-6Z^3,\\
B'&=-8X^2Z+6iXZ^2+3Z^3.
\end{aligned}
\]

The exact identities are

\[
\boxed{AN+BD=3X^7,\qquad A'N+B'D=3Z^7.}
\]

Consequently \(N,D\) have no common projective zero. The coefficient sums of each pair \((A,B)\) and \((A',B')\) are \(19+17=36\). At every finite place their Gaussian-integer coefficients have absolute value at most one. The same local argument as above, now using the scalar \(3\), proves

\[
\boxed{h([N(X,Z):D(X,Z)])\ge4h([X:Z])-\log36.}
\]

For a point of \(C:y^2=x^6-1\), the elliptic addition formula and the curve equation give, on the common affine domain,

\[
u(P+Q)=\frac{N(x,1)}{D(x,1)}=R_+(x),\qquad
u(P-Q)=R_+(-x)=R_-(x).
\]

Both sides extend to morphisms of smooth projective curves. Equality on a dense open set therefore implies equality everywhere. The displayed height lower bound applies at \(x=0,\infty\), all poles, and all exceptional affine addition denominators. Replacing \(x\) by \(-x\) preserves the height and proves the same bound for the second sign. This establishes both global inequalities required in Part I. \(\square\)

# Appendix B. The cyclotomic rank certificate {#rank-appendix}

Here is the finite descent giving rank one over \(K_0=\mathbb Q(i,\sqrt2)\). The [original proof and replay](https://github.com/towre676-cloud/crest-root-calculus/tree/main/research/isogeny-height-certificates) also establish the eighteen-point count over \(K_0\), which is not needed for the height extension.

## B.1 Four rational quadratic twists

For \(d\in\{1,-1,2,-2\}\), let \(E_d:y^2=X^3-d^3\). Translate \(X=w+d\) to obtain

\[
y^2=w^3+aw^2+bw,\qquad a=3d,\quad b=3d^2.
\]

The standard two-isogenous curve has parameters \(a'=-6d\) and \(b'=-3d^2\).

For either curve, the standard descent homomorphism sends a point with \(w\ne0\) to its squareclass \(w\), the point \((0,0)\) to the class of \(b\), and the identity to \(1\). Its image is contained in the signed squarefree divisors \(b_1\) of \(b\). Each represented class has a primitive solution of

\[
N^2=b_1m^4+a m^2e^2+(b/b_1)e^4.
\]

Exhaust the pairs primitive at \(2\) modulo \(32\) and primitive at \(3\) modulo \(27\). The real sign excludes negative classes for the original curve, since \(a^2-4b<0\). The remaining classes are exactly the following.

| \(d\) | Original descent image | Dual descent image | Rank |
|:---:|:---|:---|:---:|
| \(1\) | \(1,3\) | \(1,-3\) | \(0\) |
| \(-1\) | \(1,3\) | \(1,-3\) | \(0\) |
| \(2\) | \(1,3\) | \(1,-3\) | \(0\) |
| \(-2\) | \(1,3\) | \(1,-3,-2,6\) | \(1\) |

Every surviving class is realized: use the identity, rational two-torsion, and, for \(d=-2\) on the dual curve, the point \((-2,8)\). Multiplication of represented squareclasses supplies its companion \(6\). Thus the local survivors are the full images, not merely upper bounds. The standard two-isogeny descent formula

\[
2^r=\frac{|\operatorname{im}\alpha|\,|\operatorname{im}\alpha'|}{4}
\]

gives the four ranks in the table. The finite residue tests and represented classes are replayed exactly in the original package and independently audited in the current research package.

## B.2 Rank over the biquadratic field

The four quadratic characters of \(\operatorname{Gal}(K_0/\mathbb Q)\) give the decomposition of the rational Mordell-Weil representation into the four rational twist groups. Therefore

\[
\operatorname{rank}E(K_0)
=\operatorname{rank}E_1(\mathbb Q)+\operatorname{rank}E_{-1}(\mathbb Q)
+\operatorname{rank}E_2(\mathbb Q)+\operatorname{rank}E_{-2}(\mathbb Q)
=1.
\]

This algebraic descent uses no GRH or BSD assumption. Together with the three-isogeny in Part I, it proves rank two over \(\mathbb Q(\zeta_{24})\). \(\square\)
