# Effective squarefree-twist stopping for every nondegenerate rational branch parameter

**Exact theorem, December 9, 2026.** This is the unbounded-rational-parameter extension of `UNIVERSAL_Q_STOPPING_THEOREM.md`. It uses the same algebraic Sylvester-height argument and rational $S_3$ action, but removes the assumption that $q$ is an integer or even positive. The numerical constants are deliberately conservative; the exact $q=4,\ldots,100$ list is far more practical.

## Statement

Let $q=u/v\in\mathbb Q$ be in lowest terms with $v>0$ and
$q\notin\{0,1,-1,3,-3\}$. Put $H_q=\max(|u|,v)$. Let $m>0$ be the
smallest integer for which the three numbers

$$
r_1=mq,\quad r_2=m\frac{q+3}{q-1},\quad
r_3=m\frac{q-3}{q+1}
$$

are integers. Define

$$
C_{q,A}:y^2=A\prod_{i=1}^3(z^2-r_i^2),\qquad
E_{q,A}:Y^2=\prod_{i=1}^3(X-Ar_i^2).
$$

All six $\pm r_i$ are nonzero and pairwise distinct; the smooth projective
model $C_{q,A}$ therefore has genus two and six rational Weierstrass points.

**Theorem R (all rational parameters).** For any nonzero rational $A$, if
$\operatorname{rank}E_{q,A}(\mathbb Q)\le1$, then every rational point has
normalized abscissa $w=z/m$ with

$$
\boxed{H(w)\le K H_q^{64},\qquad
K=84672\cdot16^{16}=1561922714209135154429952.}
$$

For every signed squarefree **integer** $A$ satisfying this rank hypothesis,

$$
\boxed{|A|>84672^6\cdot16^{102}\,H_q^{408}}
$$

implies the **complete rational-point list**

$$
C_{q,A}(\mathbb Q)=\{(\pm r_1,0),(\pm r_2,0),(\pm r_3,0)\}.
$$

The inequalities hold uniformly in both the rational branch parameter $q$
and the signed quadratic twist $A$. The rank condition is essential; there
is **no claim** that all large $A$ satisfy it. If $q$ is an integer at least
four, the sharper bound from the previous theorem is
$H(w)\le84672q^{47}$ and the cutoff is $84672^6q^{300}$.

## Proof

**Integral root bounds.** Since $q=u/v$ is in lowest terms, the
three necessary denominators are

$$
\begin{split}
d_1&=v,\\
d_2&=\frac{|u-v|}{\gcd(|u+3v|,|u-v|)},\\
d_3&=\frac{|u+v|}{\gcd(|u-3v|,|u+v|)}.
\end{split}
$$

Thus $m=\operatorname{lcm}(d_1,d_2,d_3)$, and

$$
1\le m\le v|u-v||u+v|\le 4H_q^3.
$$

Since $|u\pm3v|\le4H_q$ and $u\mp v$ is a nonzero integer,

$$
|r_1|\le4H_q^4,\quad
|r_2|,|r_3|\le16H_q^4.
$$

Put $R=16H_q^4$. Both $m$ and each $|r_i|$ are at most $R$.
The five excluded parameters are exactly the rational values that
make some branch point zero, some denominator vanish, or two branch
squares coincide. In particular, for the allowed parameters the
elliptic duplication map is a basepoint-free degree-four rational
map of $\mathbb P^1$.

**Uniform duplication coefficients.** Write $S=\sum r_i^2$,
$Q=\sum_{i<j}r_i^2r_j^2$ and $P=\prod r_i^2$. The duplication quotient
in the rational coordinate $u_0=(z/m)^2$ is represented by two
homogeneous quartics with the following integer coefficient lists:

$$
\begin{aligned}
F&=(Q^2-4SP,\;8Pm^2,\;-2Qm^4,\;0,\;m^8),\\
G&=(-4Pm^2,\;4Qm^4,\;-4Sm^6,\;4m^8,\;0).
\end{aligned}
$$

Every coefficient is bounded by $H_0=21R^8$. Indeed
$|S|\le3R^2$, $|Q|\le3R^4$, $|P|\le R^6$ and $m\le R$.
The $8\times8$ Sylvester matrix of these forms is nonsingular.
Expanding its $7\times7$ cofactors gives the exact upper bound
$7!H_0^7$ on every coefficient of its adjugate. The resulting
integral degree-seven B\'ezout identities bound the common gcd of
$F(a,b),G(a,b)$ and yield

$$
\bigl|h([2]P)-4h(P)\bigr|\le\log C_4,\qquad
C_4=40320(21R^8)^7.
$$

**Rational $S_3$ height rigidity.** The source's order-three rational
automorphism on $w=z/m$ is $\rho(w)=(w+3)/(1-w)$. Its action on
$H^0(C,\Omega_C^1)$ has no invariant vector (four complex fixed points,
quotient genus zero). Hence $1+\rho+\rho^2=0$ on the Jacobian.
For any rational curve point, the three associated rational elliptic
images sum to torsion. If the elliptic Mordell--Weil rank is at most
one, then the maximum of their canonical heights is at least four
times the minimum. The $S_3$ fractional-linear matrices change
$h(w)$ by at most $\log4$, and $u_0=w^2$ doubles the naive height.
The standard exact duplication telescoping inequality now gives

$$
H(w)^{18}\le16^{15}C_4^5.
$$

Since $16^{15}\cdot40320^5\le192^{18}$ as integers, and
$R\ge1$,

$$
H(w)^{18}\le16^{15}40320^5\cdot21^{35} R^{280}
\le(84672R^{16})^{18}.
$$

Therefore
$H(w)\le84672R^{16}=84672\cdot16^{16}H_q^{64}$.

**Squarefree divisibility.** All real rational $w$ can be moved by
rational $S_3$ transformations into $0\le w\le1$. Thus an
additional nonbranch rational point has $w=a/b$ with
$0\le a\le b\le K H_q^{64}$, coprime integers. The original
sextic gives

$$
(b^3y)^2=A\prod_i(m^2a^2-r_i^2b^2)=A N(a,b).
$$

The left side is a rational square of an integer, hence an integer
square. If $A$ is squarefree then $|A|\mid|N(a,b)|$, while

$$
|N(a,b)|\le R^6b^6
\le84672^6R^{102}
=84672^6\cdot16^{102}H_q^{408}.
$$

The stated strict cutoff on $|A|$ contradicts this inequality.
Only the six branch points remain. **QED.**

## Independent verification and scope

The all-rational-parameter code `rational_parameter_bound.py` is Python
standard-library-only. It recomputes the exact minimal denominators,
checks the absence of repeated or zero branch roots, recreates both
quartic coefficient arrays and their bound, and evaluates the formula
for thirteen noninteger rational parameters (including negative $q$,
$q$ between $-1$ and $1$, fractions close to $q=\pm1$, and fractions
with large numerators/denominators). It independently checks that the
quartics reduce to the exact source arrays for all 97 integer
$q=4,\ldots,100$ models, and rejects all five excluded parameters.
The finite checks validate the implementation; **the displayed
inequalities prove the universal theorem**.

No external computational package, upper bound on $|A|$, prime-counting
hypothesis, number-field theorem or elliptic rank parity assumption
is needed for the uniform estimate. It is a rank-conditional theorem,
not a proof that rank one is common for all rational $q$. The exact
constants can be lowered substantially by specializing the
branch parameter and computing its own Sylvester adjugate.