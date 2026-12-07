# Fixed-locus exclusion with several places and finite-order symmetries

The December 3 argument bounds the number of global abscissae in a local cell and then uses a symmetry to identify them. The recovered first extension already proves the prime-order capacity lemma. Here we give a simultaneous subgroup criterion, a criterion allowing a nonunit derivative, and an order-six application at primes split in the rotation eigenvalue field.

## From a measured Jacobian to a bound on abscissae

Write a coordinate ball as $B=a+p^r\mathbf Z_p^n$, with the supremum norm, and use integral bases for any unramified field coordinates. Suppose an analytic map $F:B\to\mathbf Q_p^m$ satisfies, at **every** centre in the ball,
$$
 \|F(y+h)-F(y)-DF(y)h\|\le p^k\|h\|^2,\qquad
 \|DF(y)-DF(a)\|\le p^k\|y-a\|.
$$
Suppose the measured columns of a matrix $J$ come from forward differences of step $p^t$, with $t\ge r$, and $\|Jh\|\ge p^{-s}\|h\|$. An integral full-column-rank matrix with largest Smith exponent $s$ has this bound. A nonsingular square minor of determinant valuation $s$ also suffices for an integral matrix, by the adjugate formula. Require $r>k+s$ and measurement accuracy strictly better than $p^{-s}$ after division by the step. Then for all distinct $y,y'\in B$,
$$
 \|F(y')-F(y)\|=\|J(y'-y)\|\ge p^{-s}\|y'-y\|.
$$
Indeed, dividing the forward-difference remainder by the step bounds the column error by $p^{k-t}$. The change of derivative costs at most $p^{k-r}$. At $y$ the nonlinear remainder relative to the size of $y'-y$ costs at most $p^{k-r}$. Each is strictly smaller than $p^{-s}$, so the ultrametric inequality gives the equality. Finite-precision evaluation modulo $p^{t+s+1}$ suffices to know integral difference columns modulo $p^{s+1}$.

If all global points in the cell must satisfy one of $b$ exact right-hand sides, this gives capacity $b$ in the injective coordinate. Distinct arithmetic right-hand sides that agree at the working precision still count separately unless their equality has been proved. Each separately identified exponent vector counts as one safe upper bound, even if its logarithm coincides with another one. The source estimates have $k=1$ and the eight original centres have $s=0$, so depth three is sufficient. A branch chart in the ordinate and a sign-invariant chart in the abscissa have different fibre multiplicities. In a chart with $B_0=Y^2$ each isolated $(X,B_0)$ has at most two original abscissae, at most one when $B_0=0$, and none when $B_0$ is a nonsquare. These counts require the chart and its coverage to have been justified at the selected prime.

## A simultaneous stabilizer theorem

Let $G$ be a finite group acting on a set $X$ of global *abscissae*. For the Crest–Root family this may be the abscissae supporting a point over the base field, with all known complete $G$-orbits removed. For each certificate $i$, let $G_i\le G$ preserve the selected place or packet of places, let $\ell_i:X\to L_i$ be an equivariant label for $G_i$, and let $b_i(u)$ be an upper bound for the number of global abscissae of label $u$. Labels may be residue cells, certified exact height targets with a specified permutation action, or their common refinement. For a candidate tuple $(u_i)$, set $S_i=\operatorname{Stab}_{G_i}(u_i)$.

**Theorem.** A global abscissa with these labels has a stabilizer $H\le G$ such that for every $i$,
$$
 H\cap G_i\ \,\subseteq\, S_i,\qquad [S_i:S_i\cap H]\le b_i(u_i).
$$
It lies in $\operatorname{Fix}(H)(K)$ on the abscissa line and its curve fibre must have a $K$-point. If no subgroup passes these tests, that tuple is excluded.

**Proof.** Take $H=\operatorname{Stab}_G(x)$. Equivariance gives the inclusion, and the $S_i$-orbit of $x$ has the indicated index and is contained in the fibre of $u_i$. The fixed-locus and curve-fibre conditions are necessary by construction. A certified finite collection of tuples may be tested independently even when it is an upper set of the truly simultaneous labels. The theorem then excludes an entire global search stratum exactly when every tuple for that stratum is excluded. ∎

In particular a capacity-one label forces every element of its stabilizer to fix the global abscissa. Two such labels at distinct inert places, one fixed by $\sigma r_1$ and the other by $\sigma r_2$ for two distinct rational reflections, force a rotation to fix that abscissa: their product is $r_1r_2$ of order three. This excludes the tuple whenever the order-three fixed fibres are empty over $K$. This argument does not require a common height equation or common auxiliary prime between the labels. A union of two or more possible labels cannot be treated as a specific label until all compatible tuples have been covered. Equivariance of the height map is unnecessary for a pure residue-cell label. For a candidate path that is moved by the group, take its orbit first or use its stabilizing subgroup.

## Two rational rotation discs at a different class of inert primes

Let $K=\mathbf Q(\sqrt d)$, $\sigma$ its nonidentity automorphism, and $\rho(v)=1/(1-v)$ on the normalized sextic. The rational lift of $\rho$ preserves the property that the ordinate belongs to $K$. The transformations commute, and $g=\sigma\rho$ generates $\langle\sigma,\rho\rangle=C_2\times C_3$. A nonrational global abscissa outside the two rotation fixed points has trivial stabilizer in this cyclic group. Indeed a nonidentity stabilizer contains an element of order two or three. The unique order-two subgroup fixes exactly the rational abscissae and the unique order-three subgroup fixes precisely $v^2-v+1=0$.

Choose $p>3$ of good reduction, inert in $K$, with $p\equiv1\pmod3$. The roots of $v^2-v+1$ are distinct and rational modulo $p$. Each of their full residue discs is preserved by both $\rho$ and $\sigma$. Here $K\ne\mathbf Q(\sqrt{-3})$, so the rotation has no global fixed abscissa in $K$. Consequently every nonrational global abscissa in either disc brings five more distinct nonrational abscissae **in the same disc**. Any certified capacity at most five for the residual nonrational set therefore excludes all such points. In an injective chart on the quotient by conjugation, two exact right-hand sides give capacity at most four. A split fibre above a known rational abscissa costs one abscissa even when the two ordinates are nonrational. The global conclusion permits rational abscissae in the disc. Their own fibre tests can be run separately.

Every rational branch reflection exchanges the two fixed residues. Indeed $v\mapsto1-v$ exchanges the roots, and the other two reflections are its composites with rotations fixing each root. Quadratic conjugation fixes the two rational residues separately. This identifies the single-disc stabilizer inside the full branch and Galois group as exactly $\langle\rho,\sigma\rangle$.

For the capacity calculation let $N$ count possible *exact* targets on one injective invariant chart after discarding any target proved to have no square $B_0$. Then $2N$ bounds the abscissae there. When injectivity holds on smaller balls of depth $r>1+e$ only, sum these counts over a disjoint cover of the entire symmetry-stable set before comparing with six. A point can have images in other child balls of the same disc. Known rational solutions on the axis $B_0=0$ can be counted separately, using their actual multiplicity. Shape 6 at 19 and shape 8 at 31 each has three distinct rational abscissae in either disc, so any injective full-disc chart covering these witnesses already needs three right-hand sides there. [Explicit rational witnesses](TWIST_FAMILIES.md).

There is an exact symmetry in the square test itself. For $v=r+pX+pY\sqrt d$ in the integral basis $1,\sqrt d$, the coefficient of $p\sqrt d$ in $\rho(v)$ is $Y/N_{K_p/\mathbb Q_p}(1-v)$. Consequently $B_0=Y^2$ transforms by division by the square of that unit norm. At a rotation-fixed residue $\alpha$, its reduced multiplier is $\alpha^4$. At $p=31,\alpha=6$, the multiplier 25 cycles $27,24,11$. The other disc gives the inverse multiplier 5. Thus the three exclusions in the prime-31 table agree with the permutation of their paths. A zero first digit of $B_0$ requires a higher-precision or exact test; a nonzero nonsquare first digit suffices for exclusion.

For either local fixed root $\alpha$, passage modulo $p^2$ gives one fixed child, $(p-1)/3$ length-three orbits of rational children and $p(p-1)/6$ length-six orbits with a nonzero anti-invariant digit. The first count follows from simple-root lifting, the second from the order-three action on the remaining rational children, and the third from the absence of any order-two or order-three stabilizer. The supplied program verifies the action on every one of the $p^2$ children of each disc by arithmetic modulo $p^2$. These are residue orbit counts. They supply neither the height capacity bound nor the complete projective point list of a curve.

## A derivative test at the conjugation quotient

Assume the hypotheses of the recovered Pass VII invariant chart and of the recovered universal derivative identity for the norm height, now at such a prime. In particular the rank, finite-index character coordinates, log lattice, integral differential and change-of-variable estimates are arithmetic hypotheses. Let $m$ be the chosen formal multiplier, prime to $p$ and divisible by three, satisfying the multiplier hypotheses of that derivative identity. Take the exact local rational root $\alpha\in\mathbf Z_p$. Put $v=\alpha+p(X+Y\sqrt d)$. The normalized map $(f(v)-f(\alpha))/p$ has reduction
$$
 A X+C X^2+D Y^2
$$
in $\mathbf F_p[X,Y]$. At the fixed centre all three logs vanish: the fixed fibre projects to 3-torsion. The rational rotations cyclically permute the three local height functions after cancellation of homogeneous scaling. Write their action on differences as $T(u,v)=(v-u,-u)$ and $\lambda=\rho'(\alpha)=\alpha^2\pmod p$. In the scaled input the rotation reduces to multiplication by $\lambda$ in **both** coordinates. Restricted integral series may be reduced coefficient by coefficient, so equivariance gives
$$
 TA=\lambda A,\qquad TC=\lambda^2 C,\qquad TD=\lambda^2D.
$$
The derivative formula for the norm height at the rotation centre gives $A=2m^2(-\alpha,1-\alpha)\pmod p$ in the output convention above. It is nonzero. The eigenvalues $\lambda,\lambda^2$ are distinct. Thus the determinant test $\det(A,D)\ne0$ reduces to a **single nonvanishing test** $D\ne0$. When it passes, functional projection along the second eigenline solves uniquely for $X$ modulo $p$, followed by $Y^2$; the Jacobian determinant is $\det(A+2CX,D)=\det(A,D)$ at every residue. The usual successive linear lifts in the restricted integral chart give exactly one invariant-coordinate solution for each compatible exact right-hand side. Test $D$ by evaluating at $(X,Y)=(0,1)$ and subtracting the centre, dividing by $p$, modulo $p$. Equivariance alone does not force $D$ to be nonzero.

The argument uses the action on abscissae throughout. Positive rank of the quotient, the existence of an integral log basis, all required bad-place contents and torsion transfers are separate arithmetic questions. In particular, equality of heights or equality in a torsion quotient does not identify abscissae without an injectivity or fibre argument. Changing a prime changes the formal multiplier and reduction groups used by the original proof. At a split prime Galois conjugation interchanges the two places: apply the stabilizer theorem to their packet, or use only the decomposition group at the single place.

## A prime-31 exclusion for the previously completed target (5,13,−13)

On the three residual nonrational paths from Pass VII, neither of the two rotation discs in the quadratic completion at 31 can contain a global abscissa. This gives a new local certificate for a target whose point list already follows from Pass VII. The inherited inputs are its two rational character rank bounds, generating points up to finite index, and the three pathwise bad-place content partitions for the [24] elliptic projections. The new computation uses exactly those content exponents, whose definition is independent of the good prime at which one evaluates their norm logarithms.

Use the two fixed roots reducing to 6 and 26. At either root each [24] projection is formal throughout its disc since the reduced point is killed by three, as proved in the recovered norm-height extension. For evaluating the norm height on these images, use the [120] multiples of the two character witnesses as basis: the nonzero log determinant after division by 31, smooth reductions at every bad place and divisibility of the two height coefficients by 31 are recalculated by the verifier. These facts suffice for the finite-index interpolation by homogeneity. The rank upper bound is inherited. A fresh replay of all three archived path recursions at the bad places reproduced their respective JSON certificates byte for byte. The same exponents apply at 31 because the homogeneous [24] multiplication pairs are unchanged; only the logarithm used to evaluate the norms changes. This argument concerns only the two specified discs, so it needs formality of the projections on these discs.

Writing the normalized polynomial as $AX+CX^2+DB$, the triples at the roots 6 and 26 are respectively $((1,6),(19,29),(4,11))$ and $((25,30),(29,19),(11,4))$. Both Jacobian determinants are 18 modulo 31. At each root the program evaluates the univariate lift of the height on every pair of ordinary first digits and also checks the derivative identity and the two eigenlines. There is a second calculation of both quadratic coefficients directly from the pulled-back invariant differential. If the local ordinate at the centre is $w_0$, then $z_0'(\alpha)=24(1-2\alpha)/(2w_0)$, and cyclic permutation multiplies successive derivatives by $\lambda$. Squaring the two normalized character components and multiplying by the corresponding height coefficients gives the same $C,D$ without any finite differences of the Kummer numerators. The uniform expansion in the theorem supplies the implication from first digits to every point of the disc.

| Pass VII path | Norm right side divided by 31, modulo 31 | Forced (X,B) above 6 | Forced (X,B) above 26 |
|---|---|---|---|
| 0 | (20,0) | (26,27) | (1,11) |
| 1 | (0,20) | (30,11) | (5,27) |
| 2 | (11,11) | (6,24) | (25,24) |

The values 11, 24 and 27 are nonsquares in the prime field. Hence all six path/disc combinations are excluded. For comparison, all six retain a square $B$ at the first invariant digit at 19. Across the six prior rank-two controls, the prime-13 determinants on $(3,2,1),(3,2,-2),(5,2,-2)$ are 7, 10 and 6. The prime-19 determinants on $(3,13,1),(5,13,-13)$ are 1 and 18. The direct [48] witness logs for $(7,13,1)$ at 19 instead give normalized residues $(0,13)$, so that integral-basis test gives no certificate.

For reproduction from the repository root, run with assertions enabled:

```sh
python research/field-descent/fixed-locus/rotation_discs.py research/field-descent/quadratic/targets.json.gz
python research/field-descent/fixed-locus/alternate_chart.py research/recovered/2026-12-07/inert17-invariant-prime113-two-closures
```

The first program reads the original compressed target register and the current normalized frontier in the accompanying census overlay. The second uses the archived rational group law, Kummer maps, and analytic local evaluator to recompute the alternative-prime charts. It prints each individual path outcome, including the failed log-basis test. Its prime-31 conclusion uses the certified Pass VII contents rather than repeating the recursion at every bad prime. The finite-field enumeration requires only standard-library Python.
