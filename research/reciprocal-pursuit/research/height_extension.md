# Uniform reciprocal height bounds and higher-rank height frames

## Scope and relation to established methods

This note strengthens the supplied reciprocal-height calculation in two concrete ways. First, the rank-one bound becomes a small absolute constant: no Mordell–Weil generator, field-degree estimate, or Northcott lower bound for a generator is needed. Second, the complex multiplication of the same auxiliary elliptic curve gives a small uniform bound in rank two over fields containing the relevant cube root of unity. The resulting theorem applies, in particular, over the eighth-degree field \(\mathbb Q(\zeta_{24})\).

We then give an exact matrix certificate for higher rank. Its organizing principle is the classical Dem’janenko–Manin method: sufficiently many independent maps to a target of smaller Mordell–Weil rank give an effective height bound. The matrix formulation below is a reusable certificate interface for that principle, not a claim to have invented the general method or solved effective Mordell for arbitrary curves.

Primary references are Girard–Kulesz, *Computation of Sets of Rational Points of Genus-3 Curves via the Dem’janenko–Manin Method*, LMS J. Comput. Math. **8** (2005), 267–300, [DOI](https://doi.org/10.1112/S1461157000000991), and Veneziano–Viada, *Explicit height bounds for K-rational points on transverse curves in powers of elliptic curves*, [arXiv:2006.02538](https://arxiv.org/abs/2006.02538). The appendix by Stoll in [arXiv:1602.04097](https://arxiv.org/abs/1602.04097) compares explicit height bounds with the classical method. No priority claim is made here for the underlying height-pairing argument.

## 1. The exact reciprocal input

Let

\[
C:y^2=x^6-1,\qquad E:v^2=u^3-1.
\]

For a number field \(K\), put \(L=K(i)\). The quotient maps, extended to the smooth projective models, are

\[
P=(x^2,y),\qquad Q=(x^{-2},iy/x^3).
\]

Write \(h=h(x)\) for the absolute logarithmic height on \(\mathbb P^1\), and

\[
c=\frac{\log132}{3},\qquad d=\log36.
\]

The audited Bézout certificates in the supplied isogeny-height package establish, for every elliptic point \(R\),

\[
\tag{1}
|h(u(R))-2\widehat h(R)|\le c,
\]

and for both addition maps,

\[
\tag{2}
h\bigl(u(P\pm Q)\bigr)\ge4h-d.
\]

The exact rational functions in (2) are

\[
R_\pm(x)=
\frac{\mp2ix^3-3x^2\pm2ix}{(x^2-1)(x\mp i)^2}.
\]

Their homogeneous numerator and denominator have degree four and no common zero. Thus (2) is a global projective height inequality, including poles and the points with \(x=0\) or \(x=\infty\). Equality of the displayed rational functions on the common affine domain extends to equality of morphisms; no exceptional point is discarded.

Since inversion and squaring have the usual exact height behavior,

\[
h(u(P))=h(u(Q))=2h.
\]

Set \(A=\widehat h(P)\), \(B=\widehat h(Q)\). Equation (1) gives

\[
\tag{3}
h-c/2\le A,B\le h+c/2.
\]

Equations (1) and (2) give the additional information

\[
\tag{4}
\widehat h(P\pm Q)\ge2h-(c+d)/2.
\]

Using both signs in (4), rather than treating the diagonal separately after a coefficient search, is what removes the generator-height dependence.

## 2. A small uniform rank-one bound

**Theorem 1.** If the images of \(P,Q\) span a space of dimension at most one in \(E(L)\otimes_\mathbb Z\mathbb R\), then

\[
\tag{5}
h(x)\le B_1:=\frac14\sqrt{4c^2+(c+d)^2}
=1.53606849323388\ldots<\frac{1537}{1000}.
\]

In particular this holds for every \(C(K)\)-point whenever \(\operatorname{rank}E(K(i))\le1\). The bound is independent of the degree of \(K\), a free generator, its canonical height, and the torsion subgroup.

**Proof.** The canonical-height pairing is a positive-definite inner product on the real Mordell–Weil vector space. In a line, two vectors of squared lengths \(A,B\) satisfy

\[
\min\{\widehat h(P+Q),\widehat h(P-Q)\}
=(\sqrt A-\sqrt B)^2.
\]

If \(h<c/2\), the claim is immediate because \(B_1>c/2\). Otherwise (3) gives

\[
(\sqrt A-\sqrt B)^2
\le(\sqrt{h+c/2}-\sqrt{h-c/2})^2
=2h-2\sqrt{h^2-c^2/4}.
\]

Combining this with the lower bound (4) for both signs yields

\[
2h-(c+d)/2\le2h-2\sqrt{h^2-c^2/4}.
\]

Therefore \(h^2\le c^2/4+(c+d)^2/16\), proving (5). Torsion images give zero vectors and are included. ∎

**Corollary 2 (a pointwise rank witness).** Over any number field containing \(i\), a point with \(h(x)>B_1\) has two independent reciprocal elliptic images. This statement needs no upper bound for the rank of the entire elliptic group.

**Corollary 3 (finite enumeration).** Under the rank hypothesis of Theorem 1, enumerate the elements of the fixed field \(K\) with \(h(x)<1537/1000\), solve \(y^2=x^6-1\) exactly in \(K\), and add the two projective points at infinity. This terminates and returns precisely \(C(K)\). Standard effective number-field height enumeration supplies the finite enumeration; the theorem does not claim that naive enumeration is fast.

For a simpler multiplicative ceiling, \(H(x)=e^{h(x)}<14/3\). The numerical value of \(e^{B_1}\) is approximately \(4.6462874053\). The strict rational ceilings are checked by exact rational interval arithmetic in the companion verifier.

## 3. Complex multiplication gives a rank-two theorem

Now assume that \(L\) contains \(i\) and a primitive cube root of unity \(\zeta\). Let

\[
T(u,v)=(\zeta u,v).
\]

This degree-one automorphism preserves the canonical-height pairing and satisfies \(T^2+T+1=0\).

### 3.1 Six controlled addition maps

The source automorphism \((x,y)\mapsto(\zeta^j x,y)\) sends

\[
(P,Q)\mapsto(T^{2j}P,T^jQ).
\]

Applying \(T^j\) to their sum or difference proves, for \(k=0,1,2\),

\[
\tag{6}
u(P\pm T^kQ)=\zeta^{2k}R_\pm(\zeta^{2k}x).
\]

The exponents are understood modulo three. Multiplication by a root of unity preserves the absolute height. Consequently all six maps satisfy

\[
\tag{7}
\widehat h(P\pm T^kQ)\ge2h-(c+d)/2.
\]

This retains exactly the already audited degree-four height constant; no new analytic estimate is introduced.

### 3.2 The planar argument

**Theorem 4.** Suppose the real span of \(P,TP,Q,TQ\) has dimension at most two. In particular, suppose \(\operatorname{rank}E(L)\le2\). Then

\[
\tag{8}
h(x)\le B_{\rm CM}:=\max\left\{
\sqrt{\frac{c^2}{4}+\frac{(c+d)^2}{12}},
\frac{(3-\sqrt3)c+d}{2\sqrt3}
\right\}.
\]

For the constants above the two entries are approximately \(1.71033668246\) and \(1.63021599365\). In particular

\[
\tag{9}
h(x)<1711/1000,\qquad H(x)<28/5.
\]

**Proof.** A nonzero \(T\)-stable real space of dimension at most two is a plane, and \(T\) acts on it as a rotation through \(120\) or \(240\) degrees. Indeed \(T\) is orthogonal and has minimal polynomial \(X^2+X+1\). The six vectors \(\pm T^kQ\) lie at angular increments of \(60\) degrees. One is within \(30\) degrees of \(P\). Therefore

\[
\tag{10}
\min_{k,\pm}\widehat h(P\pm T^kQ)
\le A+B-\sqrt3\sqrt{AB}.
\]

The inequality also holds if either vector is zero. As before, it is enough to consider \(h\ge c/2\). For fixed nonnegative \(B\), the function
\(A\mapsto A+B-\sqrt3\sqrt{AB}\) is convex; it is also convex in \(B\) with \(A\) fixed. Its maximum on the rectangle specified by (3) therefore occurs at a corner. The lower/lower corner is no larger than the upper/upper one. Hence

\[
\tag{11}
A+B-\sqrt3\sqrt{AB}
\le\max\left\{
2h-\sqrt3\sqrt{h^2-c^2/4},
(2-\sqrt3)(h+c/2)
\right\}.
\]

Combine (7), (10) and (11). If the first expression on the right of (11) controls the inequality, then

\[
\sqrt3\sqrt{h^2-c^2/4}\le(c+d)/2,
\]

which gives the first entry in (8). If the second controls it, then

\[
\sqrt3h\le(c+d)/2+(2-\sqrt3)c/2,
\]

which gives the second entry. Both entries exceed the trivial small-height range as needed, and the stated maximum proves the claim. ∎

The conclusion is again pointwise: a point above \(B_{\rm CM}\) forces the four images \(P,TP,Q,TQ\) to span dimension four. The span is \(T\)-stable, so an intermediate real dimension three cannot occur.

### 3.3 A concrete rank-two number field

Let \(K_0=\mathbb Q(\zeta_8)=\mathbb Q(i,\sqrt2)\), and let

\[
L=K_0(\sqrt{-3})=\mathbb Q(\zeta_{24}).
\]

The supplied exact descent proves \(\operatorname{rank}E(K_0)=1\). The quadratic \((-3)\)-twist of \(E\) is

\[
E':Y^2=X^3+27.
\]

The explicit rational three-isogeny is

\[
\tag{12}
X=\frac{u^3-4}{u^2},\qquad
Y=\frac{v(u^3+8)}{u^3}.
\]

Substituting \(v^2=u^3-1\) gives \(Y^2=X^3+27\) identically. Its kernel is \(\{O,(0,i),(0,-i)\}\), a rational subgroup scheme of order three. Therefore \(E\) and \(E'\) have the same rank over \(K_0\). Quadratic character decomposition gives

\[
\operatorname{rank}E(L)
=\operatorname{rank}E(K_0)+\operatorname{rank}E'(K_0)=2.
\]

**Corollary 5.** Every point of \(C(\mathbb Q(\zeta_{24}))\) satisfies (8) and (9). This is an unconditional effective height bound using the audited rank certificate over \(K_0\). It makes the complete count a finite exact enumeration problem. No new count over \(L\) is asserted in this note.

## 4. Higher-rank matrix certificates

The preceding arguments are instances of a more general height-frame principle. The statement below applies to any supplied set of maps and comparisons, including nonhyperelliptic source curves.

Let \(X\) be a target set, \(h:X\to\mathbb R_{\ge0}\), and let \(v_1(z),\ldots,v_m(z)\) lie in a real inner-product space of dimension at most \(r\), for every \(z\in X\). Write

\[
G(z)_{ij}=\langle v_i(z),v_j(z)\rangle.
\]

Suppose a fixed positive-definite rational matrix \(D\) and nonnegative symmetric rational error matrices \(A,B\) satisfy

\[
\tag{13}
|G(z)_{ij}-h(z)D_{ij}|\le A_{ij}\sqrt{h(z)}+B_{ij}.
\]

Choose \(\lambda>0\) with \(D\succeq\lambda I\), and put

\[
a=\max_i\sum_jA_{ij},\qquad b=\max_i\sum_jB_{ij}.
\]

**Theorem 6 (height-frame certificate).** If \(m>r\), then

\[
\tag{14}
\lambda h(z)\le a\sqrt{h(z)}+b,
\]

and therefore

\[
\tag{15}
h(z)\le\left(\frac{a+\sqrt{a^2+4\lambda b}}{2\lambda}\right)^2.
\]

If \(A=0\), this simplifies to the rational bound \(h(z)\le b/\lambda\).

**Proof.** The Gram matrix has rank at most \(r<m\). Choose a real unit vector \(w\) in its kernel. Writing \(G=hD+R\), we obtain

\[
\lambda h\le h w^TDw=|w^TRw|\le\|R\|_2.
\]

For a symmetric matrix, the operator norm is at most the maximum absolute row sum. Equation (13) thus gives \(\|R\|_2\le a\sqrt h+b\). Solving the resulting quadratic inequality in \(\sqrt h\) proves (15). ∎

The same proof gives the useful dual statement: **above the height cutoff, the image vectors must be independent.** The ambient Mordell–Weil group need not be completely generated; a valid rank upper bound is enough when it is smaller than \(m\).

### 4.1 Obtaining a frame from explicit morphisms

For a hyperelliptic curve with abscissa \(x\), suppose elliptic maps \(f_i\) are centered so that their elliptic abscissae and those of \(f_i+f_j\) are rational functions of \(x\). Suppose exact height certificates give

\[
|h(u(f_i(z)))-d_i h(x(z))|\le e_i,
\]

and the analogous comparison with degree \(d_{ij}\) and error \(e_{ij}\) for \(f_i+f_j\). If \(|h(u(R))-2\widehat h(R)|\le c_E\), the canonical Gram matrix has leading entries

\[
D_{ii}=d_i/2,\qquad
D_{ij}=(d_{ij}-d_i-d_j)/4,
\]

and constant errors

\[
B_{ii}=(e_i+c_E)/2,\qquad
B_{ij}=(e_{ij}+e_i+e_j+3c_E)/4.
\]

These follow directly by polarization of the canonical height. Polynomial identities, resultants, and Bézout estimates can certify the rational-function comparisons. Independence of the morphisms modulo constant maps gives the familiar positive-definite degree pairing; the checker can instead require and check a positive-definite matrix certificate directly.

For a general source curve, the square-root error terms in (13) can accommodate effective comparisons between heights of divisors of the same degree. Those comparison constants remain explicit required inputs. The finite checker does not manufacture them from an arbitrary equation without a construction and proof.

### 4.2 An exact sharp rank-two matrix example

Take \(m=3\), \(r=2\), \(D=I_3\), zero square-root errors, and constant error matrix with zero diagonal and off-diagonal entries \(1/2\). Then \(\lambda=1\), \(b=1\), so (14) gives \(h\le1\).

The endpoint is attained by the Gram matrix

\[
G=\begin{pmatrix}1&-1/2&-1/2\\-1/2&1&-1/2\\-1/2&-1/2&1\end{pmatrix}.
\]

It is positive semidefinite of rank two, with eigenvalues \(0,3/2,3/2\). It is realized by the three unit vectors at angles \(0,120,240\) degrees in a plane. This exact example verifies the higher-rank certificate itself; it is not presented as a new curve census. The companion code checks its principal minors, rank, error budget, and sharp endpoint over the rational numbers.

## 5. What cannot supply arbitrary-curve termination by itself

### 5.1 A single equal-height constraint has an unbounded higher-rank cone

In a Euclidean rank-two lattice, take

\[
a=(s-kt,t+ks),\qquad b=(s+kt,t-ks),\qquad s,t,k\in\mathbb Z.
\]

Then \(\|a\|^2=\|b\|^2=(1+k^2)(s^2+t^2)\). As \(k\) varies, these are graphs of infinitely many different rational rotations. Equal height is not confined to the two rank-one diagonals \(a=\pm b\).

Even equal heights plus a bounded pairing allow \(a=(N,0),b=(0,N)\): both have arbitrarily large squared norm and their pairing is zero. Thus the two reciprocal maps, without an additional rank deficit or geometric constraint, cannot bound arbitrary higher-rank points solely from these inequalities.

A finite congruence sieve does not automatically remove this issue. For example \(a=(MN,0),b=(0,MN)\) satisfies the zero residue conditions modulo every modulus dividing \(M\), while escaping to infinity. This is a counterexample to a general inference from finite congruence information to height coercivity; it is not an assertion that the actual source-curve sieve retains those particular labels.

### 5.2 Extra linear combinations do not create extra geometric rank

Replacing a fixed list of maps by sums, multiplication maps, or isogeny compositions need not enlarge its degree-pairing rank. If the new maps are linear combinations of a fixed height frame, their leading Gram matrix factors through the old one. More rows can leave the rank unchanged. Every proposed enlargement therefore needs an independence certificate.

Complex multiplication is useful when it supplies genuinely additional real directions with controlled heights, as in §3. Its effect on the target rank must be counted simultaneously. Merely extending the field to define additional endomorphisms is not a free gain: the Mordell–Weil rank may grow as well.

### 5.3 The precise arbitrary-curve construction still needed

Theorem 6 supplies a terminating procedure for inputs with a certified positive height frame and a strict rank deficit. It does not prove that every curve admits such a frame. A general solution would need an effective construction of suitable auxiliary objects, enough independent controlled images, and either a strict rank deficit or another proved coercivity mechanism covering all exceptional directions.

The local higher-jet and joint-capacity tests in the preceding certificate package can resolve residual disks once valid local/global data are supplied. They do not change the geometric rank of a fixed collection of morphisms. Combining them with a height frame is sound; asserting that the combination must succeed for every arbitrary curve requires a further theorem.

## Reproducibility

`verify_height_extension.py` checks the exact rational ceilings, all three root-of-unity transformations of the addition maps, the three-isogeny identity, the rank-two Gram example, the finite-congruence escape family, and invalid matrix certificates. It records the mathematical hypotheses separately from the arithmetic it verifies. `height_frame.py` is the reusable exact matrix checker. Neither script infers a global rank theorem from a numerical sample.
