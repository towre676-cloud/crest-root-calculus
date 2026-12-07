# Determinant bounds and collisions of first ordinary norms

Write $r_L(n)=\#\{v\in L:Q(v)=n\}$, counting both signs, and let $d(L,L')$ be the least positive integer at which these ordinary counts differ. Write $D$ for the common **child Gram determinant**. The pairs below have identical elliptic quotient counts in every degree. The extra measurements are ordinary coefficients.

## One coefficient for the original family

In the [original construction](https://github.com/towre676-cloud/crest-root-calculus/blob/28460b9069e1c2c0391a8b3a863982a5a38b57e1/research/elliptic-quotients/opposite-secant-spectra/delay/README.md#an-infinite-family-with-identical-full-spectra), $D=1440(1+18t)$ and $d=5+36t$. Consequently $d=D/720+3$. At that index the counts, in the published secant order, are always $(0,2)$. This gives an exact one-coefficient decision after identifying the family. For the frozen panel $77,269,341,392,444,540$, the complete list of admissible parameters it separates is

$$
0,1,2,4,5,6,7,9.
$$

The first new hit is $t=9$, $D=234720$, at norm 341. The first admissible miss is $t=10$, $D=260640$, with first difference 365. Direct Gram enumeration through the maximum of the first norm and 540 verifies all admissible parameters through 15. For $t\ge15$, every off-plane vector has norm at least $5+36t>540$. The six ordered coefficient pairs stabilize at five copies of $(0,0)$ and one $(6,6)$, the latter at norm 540. The equality on the entire tail follows from the plane restriction.

## A two-parameter extension

Let $q=1$, or take a prime $q\equiv7\pmod{60}$. Write $h=q^2$. Use $t\ge0$ with $t\not\equiv3\pmod5$ when $q=1$, and $t\equiv1\pmod{5q}$ when $q>1$. Use the original secant planes
$$
L:\ x+2y+2z\equiv0\pmod3,\qquad L':\ x+z\equiv0\pmod3.
$$
On their ambient integer lattice put
$$
Q_{q,t}=hQ_0+36t(x-y)^2,\qquad
G_0=\begin{pmatrix}5&1&2\\1&5&2\\2&2&8\end{pmatrix}.
$$

**Theorem.** These children realize inequivalent refined Humbert forms of genus-two Jacobians and have equal elliptic quotient counts in every degree. Their determinant and first ordinary witness are
$$
D=1440h^2(h+18t),\qquad
d=5h+36t=\frac{D}{720h^2}+3h,\qquad (r_L(d),r_{L'}(d))=(0,2).
$$

**Proof of the determinant and first coefficient.** The parent Gram matrix has diagonal $5h+36t,5h+36t,8h$ and upper off-diagonal $h-36t,2h,2h$. Its determinant is $160h^2(h+18t)$. Each child has index three. With $r=x-y, s=x+y, v=4z+s$, one has
$$
2Q_{q,t}=(4h+72t)r^2+h(5s^2+v^2),
\quad r\equiv s\pmod2,\quad v\equiv s\pmod4.
$$
On $r=0$, the involution $(x,x,z)\mapsto(x,x,-x-z)$ preserves the norm and exchanges the two child restrictions. These plane norms are divisible by four. If $|r|\ge2$, then $Q\ge8h+144t>5h+36t$. For $|r|=1$, both $s,v$ are odd and $5s^2+v^2\ge6$. Equality requires $s=v=\pm1$, giving exactly the signed first two coordinate vectors. Only the second coordinate vector and its negative belong to a child, namely $L'$. Since $5h+36t\equiv1\pmod4$, the plane adds no vectors on the first shell.

**Proof of all-degree equality.** Modulo nine the Gram matrix is $hG_0$, with $h$ a unit. The four endpoints, the tangent kernels and the allowable isotropic lifts modulo nine in the original proof therefore give the same four neighbour bases. The two rational isometries in that proof preserve $Q_0$ and $r^2$ separately and match the two pairs of neighbours for every $h,t$. The transfer identity gives equality at every square norm. Divisor inversion gives equality of primitive square representation numbers. The replay checks the two matrix identities, the scaled neighbour bases and their unimodular changes in every example. [Original basis matrices and transfer proof](https://github.com/towre676-cloud/crest-root-calculus/blob/28460b9069e1c2c0391a8b3a863982a5a38b57e1/research/elliptic-quotients/opposite-secant-spectra/delay/README.md)

**Realization.** The norm is congruent to $(x+y)^2\pmod4$. Neither child represents one. We check the unit-square condition of the upstream primitive CM realization criterion. At primes $p\ne3$, both index-three children coincide locally with the parent. At two, $h\equiv1\pmod8$, and either $(2,1,1)$ or $(1,0,0)$ has norm $1\pmod8$, according to the parity of $t$. At three, the common child vector $(2,1,1)$ has norm $49h+36t\equiv1\pmod3$. At $p=q>1$, the parent represents one modulo $q$ since its reduction is $36t r^2$ with $t\equiv1\pmod q$. At five the coefficient $2h+36t$ of $r^2$ is nonzero for the stated parameters, and the coefficient of $(4z+s)^2$ is a unit. The resulting nonsingular binary subform represents one. At all remaining odd primes the binary restriction $x=y$ has determinant $80h^2$, a unit, so again it represents one. At odd primes a unit-square solution lifts by nonsingularity. At two a unit congruent to 1 modulo 8 is a square. These unit conditions, positivity and exclusion of norm one give the primitive realization exactly as in the upstream local-to-global proof. [Realization criterion and justification](https://github.com/towre676-cloud/crest-root-calculus/blob/28460b9069e1c2c0391a8b3a863982a5a38b57e1/research/elliptic-quotients/opposite-secant-spectra/delay/README.md#exact-enumeration-and-local-tests)

**A basis-independent one-query rule.** For either child matrix, compute the gcd of all its two-by-two minors and remove all factors of 2, 3 and 5. The resulting integer is exactly $h$. Indeed, outside those three primes both child lattices agree locally with the parent, and the variables $r,s,v$ are a local integral basis change of determinant of absolute value 8. Two diagonal coefficients in these variables are $5h/2$ and $h/2$. If $p$ does not divide $h$, these give a unit minor. At $p=q>1$ the three diagonal valuations are $0,2,2$ because $2h+36t$ is a unit. The gcd of the minors thus has valuation exactly two at $q$. Determinantal divisors are invariant under unimodular change of basis. Given the family promise, this recovers the correct $d=D/(720h^2)+3h$ from a single child Gram matrix, including at determinants with several possible first norms. Membership for an arbitrary form requires a separate identification. The replay checks this rule on both child matrices.

## Arbitrarily many distinct first norms at a common determinant

**Theorem.** For every $m\ge1$ there are infinitely many determinants $D$ supporting $m+1$ equal-quotient-spectrum pairs with distinct first ordinary norms. On the $m+1$ chosen norms, each pair has counts $(0,2)$ at its own norm and $(0,0)$ at every other chosen norm.

Choose distinct primes $q_1,\ldots,q_m\equiv7\pmod{60}$, available by Dirichlet's theorem, and set $q_0=1$. The Chinese remainder theorem yields an arithmetic progression of positive $K$ satisfying
$$
 K\equiv1\pmod{18},\quad K\equiv2\pmod5,\quad
 K\equiv18q_i^4\pmod{q_i^5}\quad(1\le i\le m).
$$
Take $K$ sufficiently large and define
$$
 D=1440K,\qquad t_i=\frac{K/q_i^4-q_i^2}{18},\qquad
 n_i=\frac{2K}{q_i^4}+3q_i^2.
$$
Here $q_i^6\equiv1\pmod{18}$, so each $t_i$ is integral. For $i>0$, $t_i\equiv1\pmod{q_i}$ follows from the modulus $q_i^5$, and $q_i^2\equiv4\pmod5$ gives $t_i\equiv1\pmod5$. For $i=0$, $t_0\equiv2\pmod5$. Thus all the pairs satisfy the theorem. The slopes of $n_i$ as affine functions of $K$ are distinct, so for sufficiently large $K$ the indices are distinct and $n_0>n_i$ for $i>0$.

For $i>0$ and $j\ne i$, $n_j\equiv3q_j^2\pmod{q_i}$. Quadratic reciprocity gives $(3/q_i)=-1$ for $q_i\equiv7\pmod{12}$, whereas every $Q_{q_i,t_i}$ value is a square modulo $q_i$. Hence both shell counts vanish. For $i=0$, every off-diagonal index is below its first off-plane vector and is odd, so the plane contributes zero as well.

A determinant-only list guaranteed to **contain every possible first index** at that determinant must therefore have unbounded cardinality. This lower bound concerns the first index. The existence of a short list allowed to use later witnesses at a given determinant is a separate question.

| Scales $q$ | Common child determinant $D$ | First ordinary norms, in scale order |
|---|---:|---|
| 1, 7 | 231,648,480 | 321,737 and 281 |
| 1, 7, 67 | 1,720,671,893,343,557,280 | 2,389,822,074,088,277; 995,344,470,821; 118,608,461 |
| 1, 7, 67, 127 | 62,644,227,443,579,139,068,126,918,880 | 87,005,871,449,415,470,927,954,057; 36,237,347,542,447,093,264,601; 4,317,669,049,251,192,641; 334,451,907,657,894,281 |

These large determinants are explicit constructions. The certificate evaluates individual shells with the displayed integer decomposition and modular obstructions, and supplies their complete count matrices. All shells through 540 on the first $q=7,t=1$ example are also enumerated in the original Gram coordinates.

## Worst-case ordinary prefix length

**Theorem.** Let two inequivalent positive ternary integral Gram lattices have equal determinant $D$ and minimum at least four. Then
$$
 d\le \left\lfloor\frac{3D}{8}\right\rfloor,\qquad
 d\le \left\lfloor\frac{D+128}{12}\right\rfloor\quad(D\ge800).
$$
In particular this holds for every realized pair under the census hypotheses, since its norms are $0,1\pmod4$ and norm one is excluded.

Take the squared successive minima $a\le b\le c$ of either child, equivalently the diagonal entries of a Minkowski-reduced Gram matrix. Schiemann's equal-determinant finite determination theorem implies $d\le\min(3c,c+3b-2a/3)$. It uses ordinary representation numbers counting all signed vectors, and its conclusion is integral equivalence. Reduction merely chooses a presentation. [Schiemann, *Mathematische Annalen* 308 (1997)](https://doi.org/10.1007/s002080050086) · [F. Rydell, Definition 5.0.1 and Theorem 5.3.4, printed p. 43](https://gupea.ub.gu.se/server/api/core/bitstreams/27343d34-fb1f-4b4e-b381-70451449a542/content#page=52)

The ternary Minkowski product inequality gives $abc\le2D$. Since $4\le a\le b$, this yields $3c\le3D/8$ and $4\le b\le B=\sqrt{D/2}$. Oppenheim's sharper ternary determinant inequality gives $4D\ge a(4b-a)c-ab^2$. Consequently
$$
 c\le\frac{4D}{a(4b-a)}+\frac{b^2}{4b-a}
    \le\frac{D}{3b}+\frac b3.
$$
The second Schiemann term is bounded by $F(b)=D/(3b)+10b/3-8/3$, convex on $[4,B]$. Since $F(4)-F(B)=(B-4)(B/6-10/3)$, $D\ge800$ puts the maximum at $b=4$. This gives the second bound. [Barnes and Trenerry, equation (1.7), recording Oppenheim's theorem and the ternary product bound](https://doi.org/10.1017/S1446788700024964)

Let $M(X)$ be the largest **ordinary** first difference among realized inequivalent opposite-secant equal-quotient-spectrum pairs of child determinant at most $X$. For $X\ge1440$, admissible original-family determinants begin at 1440 and have successive gaps at most 51,840. Thus the largest such determinant at most $X$ exceeds $X-51840$, and its explicit first difference gives
$$
 X/720-69 < M(X) \le \left\lfloor(X+128)/12\right\rfloor
 \qquad(X\ge1440).
$$
The upstream exhaustive census gives minimum determinant 1440 in this class. Every pair contributing to the maximum satisfies the sharper upper bound. Hence $M(X)=\Theta(X)$. The exponent describes the largest ordinary norm a full prefix must reach. The upstream problem about the first *elliptic quotient degree* of a pair with unequal quotient spectra uses a different extremum.

## Testing the two determinant-299520 maximizers

Both pairs attaining first ordinary norm 524 at $D=299520$ satisfy $524=D/576+4$. To test a linear continuation, keep each binary block, mixed coefficients and secants fixed and add 72 to its last diagonal entry. Both resulting pairs have unequal ordinary square counts at $42^2=1764$. In order of original last diagonal 524 and 521, the counts are $(6,2)$ and $(4,0)$. Subtracting 72 gives counts $(10,6)$ and $(4,0)$ at $30^2=900$. Even adding $72\cdot5\cdot13=4680$, preserving the last diagonal modulo all of 72, 5 and 13, gives $(10,14)$ and $(4,8)$ at $90^2=8100$. A square discrepancy rules out equality of all primitive square counts by divisor inversion. These controls rule out the indicated progressions. The ratio at 299520 remains a finite observation. Run `python maximizer_controls.py` for both independent coordinate counts on all six examples.

## Replay

Run `python determinant_families.py` to verify the [exact receipt](determinant-families.json). Run `python determinant_families.py --primes 7 67 127` to construct the four-pair example and emit its certificate. The finite calculations use Python integer arithmetic. The infinite assertions follow from the proofs above.
