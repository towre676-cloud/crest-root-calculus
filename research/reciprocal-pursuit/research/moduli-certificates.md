# A finite, exact test for a proposed moduli construction

## Scope

This note develops an operational branch of the arbitrary-curve investigation. It does **not** prove effective Mordell for an arbitrary curve. It supplies an exact certificate for one missing condition in a proposed construction, proves completeness of the degree-by-degree search for a fixed successful map, and verifies a nontrivial positive example. The construction is an application of Fan--von Känel's published rational-moduli framework, not a claim to a new general effective-Mordell theorem.

All heights below are absolute logarithmic Weil heights. The explicit height theorem invoked in this branch concerns rational points over **Q**. It is not silently extended to all number fields.

## 1. The closure condition

Let X be a geometrically integral plane curve F=0 and let

\[
q=(q_0:\cdots:q_4):X\dashrightarrow \overline M
\]

be a nonconstant rational map given by homogeneous forms of equal degree. Here the icosahedral surface is

\[
\overline M=V(\sigma_2,\sigma_4)\subset\mathbf P^4,
\]

and its five distinguished cusps are the coordinate points e_0,...,e_4. Merely checking that a collection of evaluated points avoids these cusps is insufficient. The relevant condition is

\[
Y=\overline{q(X\setminus\operatorname{Base}(q))},\qquad Y\cap\{e_0,\ldots,e_4\}=\varnothing.
\]

It includes the limits at base points of a plane presentation.

### Polynomial certificate

Suppose there is a homogeneous f in Q[X_0,...,X_4] such that

\[
f(q_0,\ldots,q_4)=F\,G,
\qquad f(e_j)\ne0\quad(0\le j\le4).
\]

Then Y avoids every cusp.

**Proof.** The identity puts every defined image point of X in the closed hypersurface V(f). Hence its closure Y also lies in V(f). Since every f(e_j) is nonzero, no cusp belongs to that hypersurface. This remains valid at base points and after normalization. No numerical limiting argument or omitted exceptional denominator is involved. ∎

The five values f(e_j) are exactly the pure-power coefficients of f. For a fixed q, they are linear functionals on the finite-dimensional space of forms f satisfying F | f(q).

## 2. An exhaustive finite search at each degree

For degree n, form all monomials X^a with |a|=n. Substitute q and reduce modulo F. The coefficient matrix of those remainders has rational entries. Its kernel W_n is the exact space of possible degree-n relations f(q)=0 on X.

If any evaluation functional f -> f(e_j) vanishes identically on W_n, no degree-n certificate exists. Otherwise choose a basis b_0,...,b_(r-1) of W_n. For

\[
f_t=b_0+t b_1+\cdots+t^{r-1}b_{r-1},
\]

each f_t(e_j) is a nonzero polynomial in t of degree at most r-1. At most 5(r-1) values of t are forbidden. Testing the 5(r-1)+1 integers from 0 through 5(r-1) therefore finds a certificate. Clear denominators and verify the polynomial identity exactly.

This is implemented in `certificates/moduli_certificate.py`. A failure at one degree is returned as `no_certificate_at_this_degree`; it is never promoted to failure of every degree or failure of every possible chart.

### Completeness for a fixed successful map

If Y avoids all five cusps, its homogeneous ideal contains, for each j, a form g_j with g_j(e_j) nonzero. Raise all forms to one common degree by multiplying g_j by the required power of X_j. The resulting linear space has nonzero evaluation at each cusp, so the finite avoidance argument produces a single f with all five evaluations nonzero. Its pullback vanishes generically on the integral curve X, and hence is divisible by F.

Thus degree-by-degree search eventually succeeds for any **fixed map whose image closure actually avoids the cusps**. This statement does not assert that an arbitrary input curve has such a map, or place a bound on the search for maps. Fixed-chart failure can also be decided by standard elimination and ideal membership; that general elimination implementation is not part of this small verifier.

## 3. The published chart and exact failures

The chart from Fan--von Känel, Section 8.2, is obtained from

\[
\begin{aligned}
t_0&=(y-z)(xy+xz-z^2),\\
t_1&=xz^2+yz^2-x^2y-z^3,\\
t_2&=x(z^2-y^2-xz),\\
t_3&=z(yz-xz+x^2-y^2).
\end{aligned}
\]

Put T=sum t_j and U=product t_j. Then

\[
q_j=-T\prod_{k\ne j}t_k\quad(j<4),\qquad q_4=U.
\]

The exact identity T sigma_2(t)-sigma_3(t)=0 implies sigma_2(q)=0; sigma_4(q)=0 follows by cancellation. The map is birational on the open sets described in that paper.

On our original sextic plane model, [0:i:1] maps to e_2 and [-1:0:1] maps to e_4. On the Gaussian quintic plane model, [0:-1:1] maps to e_2 and [1:-1:1] maps to e_1. Both pairs certify that the restricted map is nonconstant, and each cusp hit obstructs every positive certificate for that fixed chart. The verifier checks the first obstruction for each curve; the independent reciprocal audit checks both pairs.

The sextic witness is defined over Q(i), which is entirely sufficient: cusp avoidance is a geometric condition, not just a test on Q-rational points.

## 4. A positive genus-nine example

Take the hyperplane

\[
f=7X_0+2X_1+5X_2+2X_3+9X_4.
\]

Every diagonal coefficient is nonzero. Define F=f(q), a degree-12 plane polynomial with 55 nonzero terms, and let Y=V(sigma_2,sigma_4,f) in P^4. The polynomial certificate is the exact identity f(q)=F, with quotient 1. In this example the degree-one kernel search recovers that certificate uniquely up to scalar.

The point [2:3:1] of the plane curve maps to

\[
[-180:315:126:630:-140]\in Y(\mathbf Q).
\]

It lies in the birational open: direct substitution into the published inverse gives [2:3:1]. Thus the example has a rational point and a nonconstant moduli interpretation.

### Geometric smoothness and genus

Over F_11, on each of the five charts X_j=1, eliminate another coordinate using f. For the remaining equations sigma_2=sigma_4=0, form the ideal generated by those two equations and their three 2-by-2 Jacobian minors. Each of the five Groebner bases is [1]. The singular locus is empty over the algebraic closure, not merely at F_11-rational points.

Projectivity then rules out a characteristic-zero geometric singular point: its closure would specialize to a singular point in characteristic 11 after a number-field extension. The curve is a smooth complete intersection of degrees 2 and 4 in P^3. Connectedness of positive-dimensional projective complete intersections and smoothness give geometric integrality, and adjunction yields

\[
2g-2=2\cdot4\,(2+4-4)=16,\qquad g=9.
\]

The verifier also factors F over Q and confirms one irreducible factor of degree 12. Its smooth projective normalization is birational to Y and has genus 9. This is a concrete application within the published family; no novelty of the isomorphism class is asserted.

### Explicit stopping ceiling

The radical of the product of the five nonzero coefficients is 210. Fan--von Känel, Corollary 8.4, applies and gives the valid explicit plane-height ceiling

\[
h([x:y:z])\le 10^{10^{12}}\,210^{24}
\]

for all rational points on F=0. The paper's minimum radical can only improve this displayed value. A rational point enumeration up to this bound, with exact equation tests and separate normalization fibres at singular plane points, terminates. The size makes direct enumeration impractical; a complete rational-point census for this example was **not** performed here.

## 5. Why a geometric atlas is not yet arithmetic coverage

Replacing one failing chart by finitely many charts can solve geometric coverage while leaving the bad-prime problem unsolved. On P^1, the charts with coordinates t and 1/t cover every geometric point. Fix any finite set S of primes and choose distinct primes p,q outside S. At t=p/q, neither t nor 1/t is S-integral. Choosing a chart separately at each prime does not select one auxiliary object with good reduction outside the same fixed S.

Accordingly a varying auxiliary construction must prove uniform arithmetic control: the relevant bad primes and field extensions must be bounded in terms of the input curve, followed by an effective height transfer. Avoiding a cusp at the selected archimedean or rational point is weaker than that requirement.

Likewise, bounded total-degree isogenies from a fixed abelian variety offer only finitely many geometric target isomorphism classes: each kernel of degree at most B lies in the finite torsion group A[N], for N=lcm(1,...,B). A bound on edge degrees with unbounded walk length does **not** imply finiteness and was not used. A finite list of constant target isomorphism classes cannot provide a nonconstant quasi-finite moduli map from a positive-dimensional curve.

## 6. The remaining arbitrary-curve theorem

There are now three precise certificates to search for: a rank-deficient canonical-height Gram matrix with explicit error bounds; a closure-safe nondegenerate moduli model with the published arithmetic hypotheses; or a complete finite pullback from an already solved curve. Each proves termination on its own certified input class.

To meet the arbitrary-curve requirement, one must prove that **every** smooth projective curve of genus at least two over the prescribed number field eventually acquires at least one adequate certificate, or provide another general effective-height mechanism. None of the polynomial encoding, finite rank tests, fair scheduling, or successful family examples supplies that existence theorem by itself.

## Primary references

1. Fan--von Känel, *Rational points and rational moduli spaces*, arXiv:2501.17155v2, Sections 7--8 and 10: https://arxiv.org/html/2501.17155v2
2. Alpöge, *Modularity and effective Mordell I*, arXiv:2109.07917v2. Its field and moduli hypotheses are essential: https://arxiv.org/abs/2109.07917
3. Veneziano--Viada, *Explicit height bounds for K-rational points on transverse curves in powers of elliptic curves*, arXiv:2006.02538: https://arxiv.org/abs/2006.02538
4. Alpöge--Lawrence, *Conditional algorithmic Mordell*, arXiv:2408.11653: https://arxiv.org/abs/2408.11653
