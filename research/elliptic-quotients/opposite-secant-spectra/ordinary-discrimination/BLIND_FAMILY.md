# An infinite family invisible to all six frozen norms

The seven held-out rows `neighbour-062` through `neighbour-068` lie on a second exact determinant progression. Each misses the entire panel, including the first example whose two children already differ at norm 17. The congruence of the informative norms explains every miss on the infinite progression.

**Theorem.** For every integer $t\geq0$, set $c=17+24t$ and take

$$
G(c)=\begin{pmatrix}12&4&2\\4&12&6\\2&6&c\end{pmatrix},
\quad L=\{x\equiv z\pmod3\},\quad L'=\{y\equiv-z\pmod3\}.
$$

The two children occur as inequivalent refined Humbert forms of genus-two Jacobians under the published realization criterion. Their optimal elliptic quotient counts agree at every degree. The difference of their ordinary theta series is supported on indices $n\equiv1\pmod8$. Their first unequal coefficient occurs at

$$
n=c=\frac{D}{1152}+3,\qquad (r_L(c),r_{L'}(c))=(0,2),
\qquad D=\det L=\det L'=1152(c-3).
$$

Consequently all six frozen measurements agree on **every** member. The three odd indices 77, 269 and 341 are 5 modulo 8. The other three indices 392, 444 and 540 are even. For these pairs, knowing which determinant family is present gives one decisive measurement, including at parameters omitted from the original census.

## Ordinary theta coefficients

Write $Y=y+z/2$. The parent norm has the exact expression

$$
Q=12x^2+8xY+12Y^2+(c-3)z^2.
$$

When $z=2k$, the variables $x,Y$ are integral. In these coordinates the two membership conditions are $x\equiv-k$ and $Y\equiv-k$ modulo three. Swapping $x$ and $Y$ gives a norm-preserving bijection of the two children on every even-$z$ slice. When $z$ is odd, the terms $4x(3x+z)$ and $12y(y+z)$ are divisible by eight, as is $8xy$. Thus $Q\equiv cz^2\equiv1\pmod8$. These two facts prove the support statement.

If $|z|\ge3$, then $Q\ge9(c-3)>c$. For $z=\pm1$, the binary term is $12(Y+x/3)^2+32x^2/3$. At $x\ne0$ it exceeds three. At $x=0$, the half-integer $Y$ gives minimum three exactly when $Y=\pm1/2$. The four vectors at the odd-slice minimum $c$ have $x=0$, $z=\pm1$ and $y\in\{0,-z\}$. None lies in $L$ and precisely $(0,-1,1)$ and its negative lie in $L'$. All even-$z$ slices have even norm, so these are the full counts at $c$. The determinant of $G(c)$ is $128(c-3)$ and each child has index three. This proves the first-difference and determinant assertions. In particular the children are inequivalent.

## Equality of all square coefficients

The isotropic endpoints of the left plane are $v_1=(0,1,0)$ and $v_2=(1,0,1)$. The right ones are $v_3=(1,0,0)$ and $v_4=(1,1,2)$. These are four distinct points of the nonsingular conic modulo three, and the planes are opposite secants. In the endpoint order $v_1,v_3$, the following matrices give three times bases of the neighbours:

$$
 W_L=\begin{pmatrix}9&3&0\\0&1&0\\0&0&3\end{pmatrix},
 \qquad W_R=\begin{pmatrix}3&1&2\\0&3&0\\0&0&3\end{pmatrix}.
$$

The tangent hyperplanes depend on $G(c)v_i\bmod3$ and the isotropic lifts $(3,1,0)$, $(1,3,0)$ both have norm 144 for every $c$. The two neighbour lattices as subgroups of $\mathbb Q^3$ are therefore fixed. Equivalently, the columns satisfy the defining membership conditions of the scaled neighbours and both determinants are 27. Put

$$
 N=\begin{pmatrix}-5&6&3\\-6&-9&-9\\0&0&9\end{pmatrix},
 \qquad U=\begin{pmatrix}-1&0&0\\-2&-1&-1\\0&0&1\end{pmatrix}.
$$

The polynomial identities $N^{\mathsf T}G(c)N=81G(c)$ and $NW_L=9W_R U$ with $\det U=1$ prove that $N/9$ is the required isometry. For the other endpoints the integral parent isometry $(x,y,z)\mapsto(x,y+z,-z)$ fixes $x$ and $Y$, negates $z$, and sends $v_2$ to $v_4$ modulo three. Equivariance of the neighbour construction therefore supplies the second isometry for every $c$. The two matched pairs of neighbours have equal signed theta sums. The [opposite-secant transfer](../delay/README.md#reduction-to-the-parent-genus) now proves equality of the ordinary square coefficients at every degree, and divisor inversion gives equality of the primitive square counts.

## Geometric realization and the determinant progressions

The form is positive definite and $Q\equiv z^2\pmod4$. Neither child represents one. The parent has minimum at least 12 on its nonzero $z=0$ slice, even nonzero $z$ gives $Q\ge4(c-3)$, and the odd-$z$ minimum is $c$. At two, the odd-index children have the parent's completion; $Q(0,0,1)=c\equiv1\pmod8$ is a unit square. At every odd prime other than three the parent and both children have equal completions. Their common binary plane $z=0$ is nondegenerate since its determinant is 128. A nondegenerate binary form over an odd finite field represents one, and a vector of norm one modulo the prime lifts to a unit vector of norm one. At three both children contain the vector $(1,2,1)$ of norm $c+104\equiv1\pmod3$. This gives the local realization checks for every parameter. Applying the [census's primitive realization criterion](../delay/README.md#exact-enumeration-and-local-tests) establishes the geometric claim.

The archived family has $D=1440(1+18t)$ with $v_2(D)=5$. This family has $D=1152(14+24t)$ with $v_2(D)=8$. The two determinant progressions are disjoint. Their respective exact linear cutoffs are specific to their certified parent and secant constructions.

## Replay and new determinants

| $t$ | Child determinant $D$ | First difference $n$ | Counts |
|---:|---:|---:|---|
| 0 | 16,128 | 17 | 0 and 2 |
| 6 | 182,016 | 161 | 0 and 2 |
| 7 | 209,664 | 185 | 0 and 2 |
| 8 | 237,312 | 209 | 0 and 2 |
| 22 | 624,384 | 545 | 0 and 2 |
| 100 | 2,780,928 | 2,417 | 0 and 2 |
| 1,000 | 27,664,128 | 24,017 | 0 and 2 |
| 10,000 | 276,496,128 | 240,017 | 0 and 2 |

Run `python blind_family.py`. The standard-library replay verifies the coefficient matrices of the isometry identities and all residue cases of the neighbour memberships. It enumerates the complete ordinary prefix through at least $c$ in two lattice presentations for 13 selected parameters. The new determinant examples test the derived family, with the same panel kept frozen. The support and first-difference proofs cover every $t\ge0$. [Exact replay records](blind-family.json)
