# A uniform stopping theorem for every integer S3 branch parameter

**December 9, 2026. Exact algebraic result with an independent standard-library checker.**

## The theorem

For every integer \(q\ge4\), let \(m\) be the least positive integer making
\[
r_1=mq,\quad r_2=m\frac{q+3}{q-1},\quad r_3=m\frac{q-3}{q+1}
\]
integers. For nonzero signed squarefree \(A\in\mathbb Z\), let
\[
C_{q,A}:y^2=A\prod_{j=1}^3(z^2-r_j^2),\qquad
E_{q,A}:Y^2=\prod_{j=1}^3(X-Ar_j^2).
\]

**Theorem.** If \(\operatorname{rank}E_{q,A}(\mathbb Q)\le1\), then every rational
point of \(C_{q,A}\) has normalized abscissa \(w=z/m\) of height
\[
\boxed{H(w)\le84672\,q^{47}.}
\]
In particular, if
\[
\boxed{|A|>368501202188674264398198472704\;q^{300},}
\]
then \(C_{q,A}(\mathbb Q)\) consists of **exactly six rational points**
\((\pm r_1,0),(\pm r_2,0),(\pm r_3,0)\).

Unlike the earlier q=4..100 coefficient-by-coefficient results, this is a
**single symbolic theorem for all integers q>=4**, conditional only on a
rigorous Mordell-Weil rank upper bound for the indicated elliptic twist.
The large constants are deliberately elementary rather than optimized.

## Step 1. Uniform size of all coefficients

The denominators of \((q+3)/(q-1)\) and \((q-3)/(q+1)\) divide \(q-1\)
and \(q+1\), so their lcm \(m\) divides \(q^2-1\). In particular
\[
1\le m\le q^2,\qquad0<r_3<r_2<r_1=mq\le q^3.
\]
Put \(R_i=r_i^2\), \(S=R_1+R_2+R_3\),
\(Q=R_1R_2+R_1R_3+R_2R_3\), and \(P=R_1R_2R_3\). Hence
\[
S\le3q^6,\quad Q\le3q^{12},\quad P\le q^{18}.
\]

For \(u=w^2\), the elliptic duplication map has degree-four homogeneous
coordinates \((F(a,b):G(a,b))\), \(u=a/b\). Multiplying the classical
quotient formula by \(m^8\) yields the **integer** coefficient lists,
ascending from \(b^4\) to \(a^4\):
\[
\begin{aligned}
F&=(Q^2-4SP,\;8Pm^2,\;-2Qm^4,\;0,\;m^8),\\
G&=(-4Pm^2,\;4Qm^4,\;-4Sm^6,\;4m^8,\;0).
\end{aligned}
\]
These are homogeneous quartics (the factor b in G is intentional).
Every coefficient has absolute value \(\le21q^{24}\). Dividing F and G
by any common integer content can only reduce this bound. Write
\(H_0=21q^{24}\).

Since \(E_{q,A}\) has three distinct rational branch roots, the
multiplication-by-two map is nonconstant of degree four and the two
quartic forms have no common projective zero; equivalently their
8-by-8 Sylvester determinant is nonzero.

## Step 2. One resultant bound for all q

Form the Sylvester matrix \(M\) of multiplication by two homogeneous
cubics against F and G. Every matrix entry has absolute value at most
\(H_0\). Every 7-by-7 cofactor therefore has absolute value at most
\(7!H_0^7\) by expanding the determinant along its 7! permutations.

The adjugate identity \(M\operatorname{adj}(M)=(\det M)I\) supplies
integer homogeneous cubics \(U_a,V_a,U_b,V_b\), with coefficient sums
at most \(8\cdot7!H_0^7=40320H_0^7\), satisfying
\[
U_a F+V_aG=(\det M)a^7,\qquad
U_bF+V_bG=(\det M)b^7.
\]
For any primitive integer pair (a,b), these identities imply
\(\gcd(F(a,b),G(a,b))\mid|\det M|\). Therefore
\[
\begin{aligned}
H(F(a,b):G(a,b))&\ge \frac{H(a:b)^4}{40320H_0^7},\\
H(F(a,b):G(a,b))&\le 5H_0 H(a:b)^4.
\end{aligned}
\]
Thus for the absolute logarithmic projective height
\[
\bigl|h([2]u)-4h(u)\bigr|\le\log C_4,
\qquad C_4=40320H_0^7.
\]
This argument handles \(u=\infty\) using the same homogeneous
polynomials and assumes no analytic approximation or finite q bound.

## Step 3. Rank-one S3 height rigidity

The normalized \(S_3\) automorphism acts by
\(\rho(w)=(w+3)/(1-w)\). Together with reflection, it gives three
rational points with elliptic images \(Q_i\). The automorphism has
order three and four fixed points on the smooth genus-two curve, hence
its quotient has genus zero. Its action on holomorphic differentials
has no invariant vectors, so
\(1+\rho_*+\rho_*^2=0\) on the Jacobian.
The three elliptic images consequently have sum in rational torsion.
When the elliptic rank is at most one, their free coordinates are
\(n_0,n_1,n_2\in\mathbb Z\) with \(n_0+n_1+n_2=0\), hence
\(\max_i\widehat h(Q_i)\ge4\min_i\widehat h(Q_i)\).

For the normalized x-coordinate \(u=w^2\) we have \(h(u)=2h(w)\).
The matrices for \(\rho\), \(\rho^2\) and their inverses have
coefficients bounded by 3 and determinant \(\pm4\); thus the
projective height of any conjugate differs from h(w) by at most log4,
so its squared coordinate differs from 2h(w) by at most log16.
The duplication bound above gives
\[
\bigl|2\widehat h(Q_i)-h(u_i)\bigr|\le\tfrac13\log C_4.
\]
Combining the largest and smallest of the three heights yields
\[
18h(w)\le15\log16+5\log C_4
\quad\Longrightarrow\quad
H(w)^{18}\le16^{15}C_4^5.
\]

## Step 4. Bound q-polynomially using integer inequalities

Since \(H_0=21q^{24}\),
\[
H(w)^{18}\le16^{15}\cdot40320^5\cdot21^{35}q^{840}.
\]
The following integer inequality is exact:
\[
16^{15}\cdot40320^5\le192^{18}.
\]
Moreover \(84672=192\cdot21^2\), and for integer \(q\ge4\),
\(q^{840}\le q^{846}\). Thus
\[
H(w)^{18}\le(84672q^{47})^{18},
\qquad H(w)\le84672q^{47}.
\]

## Step 5. A universal squarefree-twist cutoff

By rational S3 symmetry, every nonbranch rational point has a
conjugate with normalized coordinate \(w=a/b\in[0,1]\), primitive
\(0\le a\le b\le84672q^{47}\). The original sextic gives
\[
(b^3y)^2=A\,N_q(a,b),\quad
N_q(a,b)=\prod_{i=1}^3(m^2a^2-r_i^2b^2)\in\mathbb Z.
\]
The left hand side is the square of a rational number and an integer;
therefore it is an **integer square**. Since A is squarefree, \(|A|\)
divides \(|N_q|\). But each factor has absolute value at most
\(q^6b^2\), because \(0\le a\le b\), \(m^2\le q^4\) and
\(r_i^2\le q^6\). Hence
\[
|N_q(a,b)|\le q^{18}b^6
\le84672^6q^{300},
\]
contradicting the displayed strict inequality on \(|A|\). All
nonbranch rational points are excluded. The six rational Weierstrass
points are always present, proving the theorem.

## Verification

Run `python universal_q_twist_bound.py` (Python 3 standard library only).
It checks the universal polynomial coefficient inequality and compares
its quartics, height and twist cutoffs against the **independently
verified exact 97-q Sylvester/Bezout receipts**. It also evaluates
integer q=101,1000,1000000 to test the all-q formulas well beyond
the frozen q<=100 panel. The finite tests are **controls**; the
all-q theorem follows from the displayed inequalities.

**Limits:** the theorem requires a certified elliptic rational-rank
upper bound of one, does not prove that hypothesis for every twist,
does not classify all smooth genus-two curves, and makes no claim of
formal Lean verification or of priority over prior genus-two
height/automorphism arguments.