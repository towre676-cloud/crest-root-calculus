# The Gaussian quintic after the second twist point

**Crest–Root Calculus · 29 November 2026 · Companion to EM74d and EM77**

Let $C$ be the smooth projective curve $y^2=x^5-x+1$, let $K=\mathbb Q(i)$ and let $O$ be its unique point at infinity. The overnight proof partitions $C(K)$ into five classes. Conjugation exchanges two of them. Of the four resulting cases we determine three. For the fourth we remove the generalized Riemann hypothesis (GRH) from the rank bound and determine the entire contribution of the known elliptic point and its rational multiples.

| Gaussian class, up to conjugation | Points or remaining question |
|---|---|
| $1$ | $O$ alone. The archived calculation at 1973 was independently rerun. |
| $v_2$ | $(-1,\pm1)$ and $(7/9,\pm173/243)$. The archived lift was independently rerun. |
| $v_1$ | $(0,\pm1),(1,\pm1),(8,\pm181)$. The new six-generator calculation forces every abscissa in this class to be rational. |
| $W$ and its conjugate | $(\pm i,\pm1)$ are known. Any further point requires an independent elliptic point. The rank satisfies $1\le r\le3$ unconditionally. Rank one would finish the list. |

In particular **EM77 has an unconditional route to its eleven rational points**, using the supplied rational elliptic Chabauty proof and the independently certified upper bound in this note. The original paper explicitly assumed GRH for one degree-30 field; the argument on sections 4–5 replaces that step. The sharp logarithmic height of its rational abscissae is $\log 9$, attained at $x=7/9$. The level-two Cassels–Tate pairing on the last orbit vanishes. A height ceiling on the full Gaussian list still depends on controlling its independent directions.

The starting archive supplies the covering collection, its maps, four generators on the rational $v_1$ factor, and the rational degree-ten Chabauty calculation. The separate Gaussian-quintic replay in the packet supplies the fact that rational $x$ on $C(K)$ forces rational $y$. It proves this by Chabauty at 3 on the negative twist. The new computations also isolate both surviving disks of the known line on the $W$ cover at 229.

~~~{=typst}
#pagebreak()
~~~

# 1. The second point and the index

Put $L=\mathbb Q(t)$ with $t^5-t+1=0$ and $F=L(i)$. The missing curve over $L$ is
$$Y^2=X^3+t^3 X^2+(t^2+3t)X+2t^4+t-1.$$
Its known point is $(1-2t^3-t^4,1-t^3-t^4)$. On a reduced two-cover, Denis Simon’s number-field descent returned a second point. In the following display the coefficients run from the constant term to degree four:
$$ X=\frac{676691-24914t-156243t^2-678675t^3+36340t^4}{556516},$$
$$ Y=\frac{314002322+838359977t-443874928t^2-225891243t^3-102072473t^4}{415160936}.$$
Substitution is exact. Neither point nor their sum is twice an $L$-rational point, as checked by the exact divisibility test. The cubic is irreducible over $L$, so the curve has no rational two-torsion. The two classes give rank at least two. The accompanying descent verifies both class-group computations unconditionally and gives a two-dimensional upper bound. Thus the twist has rank exactly two. Together with the rank-four factor this gives rank six over $F$.

Transport the six points to the working model in the handoff. There is no torsion over $F$. Among binary combinations one first halves the combination supported at positions $2,4,5,6$, replacing generator 6. In this changed basis one halves the combination supported at positions $1,2,5$, replacing generator 5. After these two changes none of the 63 nonzero binary combinations is divisible by two. The saturated basis and its exact field coordinates are in the receipts.

Let $\Gamma$ denote this subgroup and $R$ the kernel of reduction at all ten places above 1973. The computed index is
$$[\Gamma:R]=157860300829963173173415936
=2^{12}3^7 7^5 23^2 71^2 79^2 251^2.$$
The cokernel of reduction in the product of the ten finite groups has order $5505024=2^{18}\cdot3\cdot7$. Thus the prime divisors of the ambient group order already occur in the displayed index. For each odd prime in this factorization and for 1973, six independent reduction rows certify saturation. Each row records a degree-one prime, its defining root, the group order and the six elliptic logarithms in its subgroup of order $\ell$. The full index of $\Gamma$ in the global group is unnecessary. Its remaining possible prime factors are invertible on both the reduced images and the formal group used in the proof.

~~~{=typst}
#pagebreak()
~~~

# 2. A test inside all 97,184 residue classes

The five embeddings of $t$ give five copies of a point for each choice of $i$. Its projected coordinate must agree within each block of five. This produces eight equations on six coefficients. The reduction lattice supplies exactly 97,184 admissible residue classes. We compute the first lifting step simultaneously by using a lift of each residue point whose order is prime to $p=1973$, modulo $p^2$.

For an embedding $e$, let $N_e$ be the order of the reduced curve. Each $N_e$ is coprime to $p$. Lift a residue point by Hensel’s lemma and multiply by an integer congruent to zero modulo $p$ and one modulo $N_e$. The result is its canonical prime-to-$p$ lift modulo $p^2$. The formal logarithm of a generator divided by $p$ in this description is the formal parameter of $[N_e]G$, divided by $pN_e$, modulo $p$. The verifier checks these ten rows against the formal parameters of the reduction-kernel basis. The determinant of that change of coordinates is a $p$-adic unit.

At each point of the special fibre we use a regular quotient for the projected coordinate, or its reciprocal at a pole. If a regular quotient is $n/d$, its derivative along the invariant vector field is $(d\,Dn-n\,Dd)/d^2$. Its value on the canonical lift gives the constant term. These data give the eight linear congruences for one digit of the six coefficients. The replay computes them from the archived curve equations.

| First-digit decision | Count |
|---|---:|
| Inconsistent at full column rank | 95,148 |
| Consistent, full column rank, both blocks identical point by point | 1,952 |
| Consistent, full column rank, unequal blocks | 4 |
| Consistent, column rank five, unequal blocks | 80 |

On a full-rank disk at most one coefficient vector solves the eight equations: a six-row minor is invertible after dividing the equations by $p$. Two potential solutions with the same reduction would otherwise have a first differing digit violating this invertible linear system. On an identical-block disk, conjugation interchanges the blocks and sends a global lift to another lift in the same disk. Uniqueness therefore forces the point on the elliptic curve to be fixed by conjugation. Its projected abscissa belongs to both $L$ and $K$, so it is rational. This argument decides all 1,952 disks for the nonrational-point question at once.

~~~{=typst}
#pagebreak()
~~~

# 3. The 84 unequal-block exceptions

On each rank-five disk write a solution of the first linear system as $a+t k$, where $k$ spans its kernel. Changing the next six digits changes the next obstruction by a vector in the column space of the same derivative matrix. Project onto its left kernel. The obstruction becomes a vector of quadratic polynomials in $t$ over $\mathbb F_{1973}$.

To see the degree bound, translate the differential of a regular integral function along points in the formal group. A displacement in $p\mathbb Z_p$ gives a term of degree $n$ with valuation at least $n-v_p(n!)$ by iterated invariant differentiation. At this good prime all terms of degree $n\ge3$ vanish modulo $p^3$. A generator of the kernel direction acts by such a displacement at every embedding. Values at $t=0,1,2$ determine the obstruction modulo $p$, and the program also checks $t=3$. It tests all 1,973 residues for a common zero. **All 80 rank-five disks fail.** The receipts include the individual projected quadratics. For rank-six disks the first-digit solution is unique and the next obstruction is a constant.

The four unequal-block disks that remain have ordered abscissa residues $(105,314)$ or $(314,105)$. They belong to the elliptic cover, so one further equation applies to every point that could come from the original curve. At the embedding where $x=314$ that equation requires a square with residue
$$314^5-314+1\equiv1812\pmod {1973},\qquad
1812^{986}\equiv-1\pmod {1973}.$$
This rules out every lift to $C(K)$ in these four disks. Thus the $v_1$ class contributes only rational abscissae, at all heights. The independent negative-twist calculation then gives rational ordinates, and the six points of the rational $v_1$ class exhaust it.

As controls, the two archived Gaussian working models were rebuilt from their saved saturated bases. The first model regenerated 9,104 classes and two surviving representatives over infinity. The second regenerated 744 classes and four surviving representatives. Each count and every coordinate of every surviving representative matched the archive after sorting its list of survivors. The original rational $v_1$ degree-ten Chabauty calculation on 70,657 classes is inherited from the handoff. Its main receipt records 70,646 immediate failures, six finite survivors and five flagged cases. Its separate precision receipt eliminates four flags; the handoff’s infinity calculation handles the fifth.

~~~{=typst}
#pagebreak()
~~~

# 4. Certifying the two degree-30 descents

Both descents use a degree-30 field $A$ containing the same degree-15 field $H$. The two fields $A$ are different. The defining polynomials, embedding tests and local witnesses are in the replay. PARI certifies that $H$ has signature $(3,6)$, discriminant $2869^6$, class number one and eight independent free units. Including $-1$, the group of unit squareclasses has dimension nine.

Let $S$ be the indicated finite set of rational primes, with all primes above them inverted. Suppose the $S$-ideal class group of $A$ has even order. The quadratic extension $A/H$ acts on the space of its quadratic class characters. An involution on a nonzero vector space over $\mathbb F_2$ fixes a nonzero vector since $(\sigma-1)^2=0$. Class field theory gives a quadratic extension $T/A$ unramified at finite primes, split at the primes above $S$, and split at real places, whose character is fixed. Consequently $T/H$ is Galois of degree four.

In the Gaussian case $A=H(i)$. All places of $H$ over 2 are unramified over $\mathbb Q_2$, so adjoining $i$ ramifies there. The inertia subgroup in $T/H$ has order two and maps nontrivially to $\operatorname{Gal}(A/H)$. This excludes a cyclic group of order four. In the rational case the signature of $A$ is $(2,14)$, so some real place of $H$ becomes complex. Complex conjugation supplies the same order-two element outside $\operatorname{Gal}(T/A)$. In either case $T/H$ must be biquadratic.

There must therefore be another quadratic subfield $H(\sqrt u)$ distinct from $A$. In the rational case the discriminant identity $|D_A|=|D_H|^2$ shows that $A/H$, hence $T/H$, is unramified at every finite prime. All valuations of $u$ are even. In the Gaussian case the same holds away from 2. At a dyadic place the splitting of $T/A$ forces the local squareclass of $u$ to be either $1$ or $-1$, again of even valuation. Since $H$ has class number one we may take $u$ to be a global unit.

For the Gaussian case the odd-prime residue characters at primes split in $H(i)/H$ have rank seven on the nine unit classes. Testing both permissible signs at the dyadic places leaves exactly $1$ and $-1$. For the rational case the residues of the nine units at the tested odd primes of $A$ give rank eight. The one-dimensional kernel already contains the class defining $A/H$, because that class is a square in $A$. In either case the required distinct quadratic subfield is impossible. This proves that the respective $S$-class groups have odd order.

~~~{=typst}
#pagebreak()
~~~

# 5. What the descent now proves

For the Gaussian $W$ case we used $S=\{2,3,5,7,11,13,17,19,23,151\}$. For the rational cover used in EM77 we used $S=\{2,3,7,11,17,19,23,29,151\}$. Enlarging $S$ introduces no spurious final decision: at each added good prime we impose even valuations on a putative Kummer class. Oddness of the $S$-class group proves that every squareclass with the prescribed valuation support has an $S$-unit representative. The local checks do not require the full class number of either degree-30 field.

For each descent we check that each proposed $S$-unit has support in the indicated set. Valuation parity and quadratic residue characters at additional good primes give a full-rank matrix on the proposed generators. The number of independent columns is exactly the dimension from the $S$-unit theorem, namely $r_1+r_2+\#S_A$. This proves that the list generates all $S$-unit squareclasses. The check is performed on the actual list used inside each descent. The base-field class group and units are separately certified. The norm, all bad-place tests, added good-place valuation tests and applicable sign conditions are then imposed as in the original descent.

| Application | Certified $S$-unit dimension | Selmer upper bound | Consequence |
|---|---:|---:|---|
| EM77, elliptic curve over the degree-ten unordered-pair field | 83 | 5 | The five known independent points reach the upper bound. The GRH proviso on the rational completeness proof is discharged. |
| EM74d, elliptic curve over $F$ for the class $W$ | 72 | 3 | The upper bound is unconditional. At least one infinite-order point is known. |

For $W$ a point with abscissa $i$ gives the base point on the quartic $w^2=(i-t)(x^5-x+1)/(x-t)$. Its opposite ordinate gives the known elliptic point. Conjugation gives the companion class. The two other Selmer dimensions could contain additional independent points or reflect a gap between the Selmer group and the Mordell–Weil group. A root number alone does not certify the algebraic rank here. For a point in any independent direction, the lift would also have to satisfy the projection equations and the original curve equation. Section 6 settles the known direction, including all its divisions over $F$.

A separate bounded search tested $7^{10}=282475249$ quartic abscissa numerators for each denominator 1 and 2 in the power basis $1,t,\ldots,t^4,i,it,\ldots,it^4$. Both runs recovered $x=i$ and both signs. The height-independent result below uses different evidence.

~~~{=typst}
#pagebreak()
~~~

# 6. The known line on the last cover

Write $E$ for the elliptic model of the quartic in section 5. Its origin and a second point $G$ lie over $x=i$. Define $D$ to be the subgroup of all $P\in E(F)$ for which some nonzero multiple of $P$ belongs to $\mathbb ZG$. **The only points of $D$ lying above an abscissa of a point of $C(K)$ are the origin and $G$.** Consequently all fifteen known points exhaust $C(K)$ if the auxiliary rank is one.

At $q=229$ there are two degree-one choices of $t$ at each choice of $i$. The four orders of $G$ are $205,245,15,245$. Their least common multiple is $N=30135$. For each of the $N$ coefficients the verifier reduces the multiple at all four places, requires the same projective abscissa within each pair over $i$, and tests $x^5-x+1$ for a square at each finite abscissa. Exactly $0,1\pmod N$ survive. Reductions at six distinct primes exclude torsion over $F$. For every prime dividing an **ambient** group order at 229, and for 229 itself, another good reduction detects that $G$ is indivisible. The primes needed are $3,5,7,17,41,229$. This includes 17, which divides an ambient order but does not divide $N$.

In the cyclic group $D$, the index of $\mathbb ZG$ is therefore coprime to the ambient orders and to 229. Every element of $D$ is represented locally by the same integer coefficient to arbitrary precision at all four places: solve the division congruence modulo the least common multiple of the ambient orders times $229^k$, then let $k$ increase. A surviving point thus has the local form $n_0G+a[ N ]G$ at all four places for one $a\in\mathbb Z_{229}$ and $n_0=0$ or $1$.

Use the formal parameter $z=-X/Y$ at the elliptic origin. In the order $(i,t)=(107,159),(107,164),(122,159),(122,164)$, the residues $z([N]G)/229$ are respectively **211, 15, 83, 31**. At the origin the projected function is $i-z+O(z^2)$ with integral coefficients. For any nonzero $a\in\mathbb Z_{229}$, the elliptic formal logarithm and its inverse preserve the leading term, so $z(a[N]G)$ divided by $229a$ has the same residue as $z([N]G)/229$. In the first pair these residues differ. Equality of projected coordinates at the two places therefore forces $a=0$. The involution $P\mapsto G-P$ handles the disk of $G$: on a degree-two map to the line, each fibre divisor is linearly equivalent to the fibre $O+G$ above $i$. Thus the involution preserves the projection and interchanges the two surviving disks. This proves the assertion on $D$ without a rank-one hypothesis.

For this curve the outstanding question is consequently whether any point independent of $G$ in this final cover can lift a Gaussian point. A proof that the rank is one suffices. The unconditional upper bound is three. The rank-one implication and the elementary membership of all fifteen points can be replayed separately from the much larger 1973 computation.

**References.** D. Simon, *Computing the Rank of Elliptic Curves over Number Fields*, LMS Journal of Computation and Mathematics; N. Bruin and E. V. Flynn, *Towers of 2-covers of hyperelliptic curves*. The input archive and this companion supply the curve-specific computations.

~~~{=typst}
#pagebreak()
~~~

# 7. Two explicit coverings for the remaining rank test

The $W$ descent produces a three-dimensional space over $\mathbb F_2$. To make the next obstruction computable, the replay exports each basis column as a product of elements of the certified 72-dimensional $S$-unit group. It then identifies the squareclass of the known elliptic point $G$. The resulting data define two particular genus-one coverings over $F$.

On the integral elliptic model $Y^2=P(X)$, write $A=F[\alpha]/(P(\alpha))$, with $P$ the monic cubic. The squareclass of $G$ is $X(G)-\alpha$ in $A^\times/A^{\times2}$. At auxiliary odd primes of $A$, evaluate the quadratic character of each of the three Selmer generators and of $X(G)-\alpha$. Three primes above 31 give row masks 1, 6 and 2, respectively. The observed bits of the known point are 1, 0 and 0. The matrix has rank three. Thus its observations identify a unique vector in the Selmer group. In the stored binary-mask convention, $G$ has mask **1** and the quotient basis has masks **2 and 4**. Each bit refers to a column of the Selmer matrix in its stated basis. The packet gives the elements and the defining field, so it also specifies the squareclasses independently of those labels.

For either quotient representative $d$, or for their product, take $z=z_0+z_1\alpha+z_2\alpha^2$ and expand
$$d z^2=U_0(z)+U_1(z)\alpha+U_2(z)\alpha^2.$$
The $U_j$ are ternary quadratic forms over $F$. The corresponding covering in projective three-space has equations
$$U_2(z)=0,\qquad U_1(z)+w^2=0.$$
On $w\ne0$ its elliptic abscissa is $U_0(z)/w^2$. Taking norms gives the ordinate $\sqrt{N_{A/F}(d)}\,N_{A/F}(z)/w^3$ for one choice of square root. The program checks this norm is a square and supplies its square root. It records all coefficients and tests the quadratic expansion on basis vectors and each pairwise sum. These tests determine the whole quadratic identity in characteristic zero.

Let $a,b$ denote the two quotient classes. The alternating Cassels–Tate pairing on the 2-Selmer group vanishes on the image of $E(F)/2E(F)$. If its value on $(a,b)$ is nonzero, its radical here is exactly the line generated by $G$. That would force elliptic rank one and, by section 6, give the complete Gaussian list. A zero pairing would leave open whether higher descent distinguishes the classes or new elliptic points realize them. For mask 4, the first norm-equation solution had a 355 KiB coordinate file. Multiplication by norm-one elements first balances the valuations at conjugate prime ideals, then the archimedean logarithms. It gives an 863-byte exact point on the same conic. The program checks the final norm and conic equations. The packet supplies quadrics for masks 2, 4 and their sum 6. Exact points on all three auxiliary conics give compatible binary quartic models. The local product for these models is evaluated in section 8. A point on an auxiliary conic parametrizes the conic. An elliptic generator would require a point satisfying the second quadratic equation as well.

The construction of the $x-\alpha$ descent is described by Denis Simon in *Computing the Rank of Elliptic Curves over Number Fields*. For the rank test, see Tom Fisher, *On binary quartics and the Cassels–Tate pairing*, Research in Number Theory 8 (2022), article 74, DOI 10.1007/s40993-022-00376-z.


~~~{=typst}
#pagebreak()
~~~

# 8. The level-two pairing vanishes

**Theorem.** The Cassels–Tate pairing on the three-dimensional 2-Selmer group of the $W$ elliptic curve over $F$ is identically zero. The natural map from its 4-Selmer group onto its 2-Selmer group is surjective.

Given a conic matrix $M$, its certified point $Q$, and a line direction $R=sR_1+tR_2$, the expression $(R^TMR)Q-2(Q^TMR)R$ parametrizes the conic. Substitution in the second quadratic equation gives a binary quartic. For the first input in the pairing we extend a primitive integral multiple of $Q$ to a basis with determinant one over the integers of $F$. This eliminates extraneous denominator primes from the working quartic. The verifier checks the determinant, the conic identity, smoothness and the change of variables that puts the quartics at common invariants $I,J$.

We use Fisher’s Theorem 3.1 with masks $(6,2,4)$. His cubic algebra identifies with $A$ by sending $\varphi$ to $-(\alpha+a_2/3)/3$, where $a_2$ is the quadratic coefficient of $P$. The verifier checks the cubic relation, the labels at 31, the square relation among the three cubic invariants and the Hessian identity. Fisher’s formula expresses the pairing as a product of Hilbert symbols of the leading coefficient of quartic 2 and a quadratic form evaluated at a local point on quartic 6. We divide the quadratic form by a generator of its coefficient ideal over $F$. Hilbert reciprocity preserves the global product. The resulting form is integral and primitive at every finite place.

All archimedean places are complex. The denominator, quartic discriminant, leading coefficient and small residue fields leave exactly the rational primes $2,3,5,7,19,53,151,34297$ for evaluation. Outside them Fisher’s good-reduction criterion gives local sign $+1$. Of the 28 places above those primes, the leading coefficient is a square at nine. At the other nineteen the verifier supplies an explicit local abscissa at which the quartic is a nonzero square and the quadratic form is nonzero. Only one place above 2 and one above 53 contribute $-1$. The product is $+1$, the trivial pairing value. Using masks $(4,2,6)$ and a different integral parametrization gives $+1$ again. The individual nontrivial place above 53 changes. Both sets of witnesses are included.

The known point pairs trivially and the quotient by its class has dimension two. Alternation and the computed value therefore give the zero pairing on the full space. The radical on the 2-Selmer group is the image of the 4-Selmer group. If the elliptic rank is one, the two unexplained classes in $\mathrm{Sha}[2]$ must have independent lifts to $\mathrm{Sha}[4]$: in particular $\mathrm{Sha}[4]$ then contains $(\mathbb Z/4\mathbb Z)^2$. If the rank is three, the classes have global point representatives. The computation supplies neither two independent points nor a rank-one certificate. EM74d remains partial. The eleven rational points, the exclusion of all nonrational points in $v_1$, and the isolation of the known Gaussian line at 229 are unconditional.

**Reference.** T. Fisher, *On binary quartics and the Cassels–Tate pairing*, Theorem 3.1 and Remark 3.3, DOI 10.1007/s40993-022-00376-z.
