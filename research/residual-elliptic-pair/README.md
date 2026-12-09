# Three residual twists: exact elliptic-product sieve interface

**Status (9 December 2026):** explicit global algebraic maps, involution identities, exact trace replay and a finite-index group-theoretic sieve reduction. **Not** a completed Mordell-Weil sieve, new rational-point list, or new rank certificate. This is a companion for the three remaining rational-abscissa twists from the December 9 Crest-Root research pass; it does not replace the separate quadratic Chabauty certificates.

## Source models and the two quotient maps

For the three cases write
\[
C_{A,\mathbf r}:\quad y^2=A\prod_{j=1}^3(z^2-r_j^2).
\]

| Original twist | \(A\) | Positive branch roots \(r_1,r_2,r_3\) |
|---|---:|---|
| \(t=-85\) | \(-85\) | \(273,28,15\) |
| \(t=-330\) | \(330\) | \(1518,78,55\) |
| \(t=-2210\) | \(2210\) | \(1518,78,55\) |

The sign for seed 7 includes its original scale \(c=-1\), giving \(A=t c^3>0\) in the latter cases. These are the exact signed equations recorded by the source's residual-height certificate.

Define two smooth elliptic curves
\[
\begin{aligned}
E_+ &: v^2=A\prod_j(u-r_j^2),&
\pi_+(z,y)&=(z^2,y),\\
E_- &: w^2=A\prod_j(1-r_j^2t),&
\pi_-(z,y)&=(1/z^2,y/z^3).
\end{aligned}
\]

All coefficients and maps are over the rationals. Both maps have degree two, and their extensions across the omitted affine points exist on the smooth projective models. An exact polynomial identity is
\[
g(t)=t^3f(1/t),
\qquad
f(u)=A\prod_j(u-r_j^2),\quad g(t)=A\prod_j(1-r_j^2t).
\]
The pullbacks of the invariant differentials are
\[
\pi_+^*(du/v)=2z\,dz/y,\qquad
\pi_-^*(dt/w)=-2\,dz/y.
\]
They span \(H^0(C,\Omega_C^1)\).

## Exact (2,2)-splitting, without a Jacobian basis assumption

Put \(\sigma(z,y)=(-z,y)\), \(\iota(z,y)=(z,-y)\) and \(\tau=\sigma\iota=(-z,-y)\). The two elliptic maps are quotient maps for \(\sigma\) and \(\tau\), respectively. The hyperelliptic involution \(\iota\) acts as \([-1]\) on \(J(C)\), hence \(\tau_*=-\sigma_*\).

Let \(\chi=\pi_+^*+\pi_-^*:E_+\times E_-\to J(C)\) and \(\psi=(\pi_{+*},\pi_{-*}):J(C)\to E_+\times E_-\). The norm relations give
\[
\pi_+^*\pi_{+*}=1+\sigma_*,\qquad
\pi_-^*\pi_{-*}=1+\tau_*.
\]
Adding them yields \(\chi\psi=[2]\) on \(J(C)\). The cross terms \(\pi_{+*}\pi_-^*,\pi_{-*}\pi_+^*\) vanish because they map opposite involution eigenspaces; each diagonal push-pull is \([2]\) by degree two. Hence
\[
\boxed{\ \chi\psi=[2]_{J(C)},\qquad\psi\chi=[2]_{E_+\times E_-}\ }.
\]
These are the two dual (2,2)-isogenies. Their kernels have order four.

In particular, every class in the quotient
\[
(E_+\times E_-)(\mathbb Q)/\psi(J(C)(\mathbb Q))
\]
has order dividing two. **For an exclusion sieve, it is safe to search the full product \(E_+(\mathbb Q)\times E_-(\mathbb Q)\) instead of a saturated Jacobian Mordell-Weil group**: this is a superset of the images of rational curve points. One still needs certified full elliptic Mordell-Weil bases to enumerate product residues, and finite-level survival cannot substitute for the required global uniqueness argument. Thus this observation removes one possible input dependency for a *successful exclusion*, not the entire termination difficulty.

## Complete affine rational-point test in product coordinates

On these three curves, \(A\) is not a rational square, so no rational point occurs at infinity. Also
\[
f_C(0)=-A(r_1r_2r_3)^2,
\]
and \(-A\) is not a rational square, so there is no rational point with \(z=0\). Every rational point therefore lies in the nonzero affine charts of both quotient maps. For such a point,
\[
u\,t=1,\qquad u=z^2\in\mathbb Q^{\times 2},
\qquad w=v/z^3.
\]

Conversely, let \((u,v)\in E_+(\mathbb Q)\) and \((t,w)\in E_-(\mathbb Q)\) be affine with \(ut=1\) and \(u\) a nonzero rational square. Then
\[
w^2=g(1/u)=f(u)/u^3=v^2/u^3.
\]
When \(v\ne0\), exactly one choice of \(z=\pm\sqrt u\) satisfies \(w=v/z^3\); it gives one point \((z,v)\in C(\mathbb Q)\). If \(v=w=0\), both signs are branch points. Thus this condition is a **complete equivalence**, not merely a necessary local test, once the elliptic groups are known.

This gives the target predicate for the next global product-Mordell-Weil sieve: over the known full elliptic bases, impose \(u(P_+)u(P_-)=1\) and rational square \(u(P_+)\). At finite primes impose the reductions of the same equations on the coefficient vectors *simultaneously*. Combine any residual known-point discs with certified local uniqueness or a global height theorem.

## Frobenius identity and twist reuse

For any odd good prime \(p\), write \(S_C=\sum_z\chi_p(f(z^2))\), \(S_+=\sum_u\chi_p(f(u))\) and \(S_-=\sum_t\chi_p(g(t))\). As \(z\mapsto z^2\) has \(1+\chi_p(u)\) preimages in \(\mathbb F_p\),
\[
S_C=S_++\sum_u\chi_p(u f(u)).
\]
Using \(t=1/u\) for \(u\ne0\) and \(g(0)=A\) gives \(\sum_u\chi_p(u f(u))=S_--\chi_p(A)\). Counting the two infinity points when \(A\) is a square (and zero otherwise) yields the exact identity
\[
\boxed{\ #C(\mathbb F_p)=\#E_+(\mathbb F_p)+\#E_-(\mathbb F_p)-(p+1)\ }.
\]
This verifies the elliptic decomposition independently of the Jacobian-isogeny argument. The accompanying standard-library program recomputes it at 39, 38 and 37 good primes below 200, respectively, and writes the integer monic Weierstrass \(a\)-invariants of each quotient.

The twists \(-330\) and \(-2210\) use the **same** roots \((1518,78,55)\). Their quotient pairs are quadratic twists of one another by
\[
330\cdot2210=100\cdot7293,\qquad 7293=3\cdot11\cdot13\cdot17.
\]
At good primes the elliptic traces therefore obey
\[
a_p(E_{\pm,-2210})=\left(\frac{7293}{p}\right)a_p(E_{\pm,-330}).
\]
Both relations were independently checked at 86 good primes below 500. This means the two outstanding cases can share one code path for the shape and local geometry; their Mordell-Weil ranks, generators and global point sets still need to be determined separately.

## Reproduction and proof boundary

Run the standard-library \`verify.py\` from this directory. It checks exact reciprocal cubic coefficients, rational branch mapping, normalized integer Weierstrass models, the absence of rational \(z=0\)/infinity, the finite-field trace identity, and both twist-transfer traces. The *symbolic geometric proof* of the (2,2) isogeny is written above; the finite-prime checks are an independent test, not a proof of a general theorem.

This change does **not** supply saturated bases for \(E_\pm(\mathbb Q)\), a synchronized finite-index coefficient sieve, a certified uniqueness argument on the surviving local discs, or a complete rational-point list. Use the main source's six global two-cover squareclasses and height-gap theorem as necessary constraints, not as substitutes for these open steps. The existing 21/24 complete rational-abscissa results are unchanged.

Classical references for norm maps and split Jacobians: Kani-Rosen elliptic quotient correspondences, and standard genus-two bielliptic involution theory. This note's contribution is the exact source-specific formula and a transparent reusable computation; it makes **no claim of historical priority** for the general (2,2)-split construction.

## Further result: explicit rational 3-isogeny between the two quotients

The two elliptic factors are **not unrelated**: for each of the three twists they are linked over \(\mathbb Q\) by a degree-three isogeny. This is stronger than the geometric \(j\)-invariant relation suggested by the modular curve \(X_0(3)\). The precise source rational three-torsion kernel and rational target coordinate change are:

| Twist | \(r\), the kernel 3-division abscissa on \(E_+\) | \(m\) | \(d\) |
|---|---:|---:|---:|
| \(-85\) | \(112455\) | \(21\) | \(-6983005\) |
| \(-330\) | \(-4312440\) | \(66\) | \(784995090\) |
| \(-2210\) | \(-28880280\) | \(66\) | \(5257088330\) |

Write the integral normalized \(E_+\) model as \(Y^2=f(X)=X^3+a_2X^2+a_4X+a_6\), where the normalization in \`verify.py\` is \(X=c_3u,\ Y=c_3v\) for \(v^2=c_3u^3+c_2u^2+c_1u+c_0\). For each row the rational number \(r\) satisfies the **exact** 3-division-polynomial identity

\[
3r^4+4a_2r^3+6a_4r^2+12a_6r+4a_2a_6-a_4^2=0.
\]

Thus the subgroup \(\{O,\pm P\}\), with \(X(P)=r\), is stable under \(\mathrm{Gal}(\overline{\mathbb Q}/\mathbb Q)\). The generator \(P\) need not itself be rational. Set \(v=2f'(r)\) and \(h=f(r)\). Vélu's rational functions for this subgroup are

\[
X_V=X+\frac{v}{X-r}+\frac{4h}{(X-r)^2},\qquad
Y_V=Y\left(1-\frac{v}{(X-r)^2}-\frac{8h}{(X-r)^3}\right).
\]

They satisfy \(Y_V^2=X_V^3+a_2X_V^2+(a_4-5v)X_V+(a_6-4a_2v-7(4h+rv))\) **identically** after substituting \(Y^2=f(X)\). The coordinate change

\[
\boxed{X_-=m^2(X_V-d),\qquad Y_-=m^3Y_V}
\]

transforms that Vélu quotient **over \(\mathbb Q\)** into the integral normalized \(E_-\) equation for each of the three rows. It is an explicit separable isogeny \(\alpha:E_+\to E_-\) of degree three, with differential relation

\[
\alpha^*(dX_-/Y_-)=(1/m)\,dX/Y.
\]

All these exact identities, including degree-three rational-map numerator, are verified by \`verify_three_isogeny.py\` using SymPy polynomial arithmetic. The candidate kernels and coordinate changes are explicit witnesses, not numerical recognition; the checker substitutes them directly into the two actual cubic equations. It does not claim their discovery was new to the literature.

**Mordell-Weil sieve consequence.** Let \(\widehat\alpha:E_-\to E_+\) denote its standard dual, so \(\alpha\widehat\alpha=[3]_{E_-}\). Consequently

\[
3E_-(\mathbb Q)\subseteq \alpha(E_+(\mathbb Q)),
\quad E_-(\mathbb Q)/\alpha(E_+(\mathbb Q))
\text{ is finite and killed by }3.
\]

A certified basis for **one** quotient, plus the finite 3-isogeny cosets, is enough to parameterize the other quotient group. In particular, the two Mordell-Weil ranks are equal over \(\mathbb Q\), and both elliptic factors of the genus-two Jacobian have that rank. A product sieve may therefore be formulated using one rank-\(r\) integer coefficient vector per factor, shared known group data and finitely many 3-isogeny cosets. This does not prove that the remaining rank is one, nor that any particular coset survives, nor does it replace the global height/uniqueness argument.

The two \(-330,-2210\) examples are additionally quadratic twists of the **same** pair of 3-isogenous models by character \(7293\). Thus one can share the rational-map templates and local descent across both while maintaining distinct arithmetic coset and rank certificates.

## Uniform theorem for both entire twist families

The numerical isogenies above are instances of an exact **one-parameter identity over the rational function field \(\mathbb Q(A)\)**. Fix one of the two root triples, put \(s_j=r_j^2\), and set
\[
S=s_1+s_2+s_3,\quad Q=s_1s_2+s_1s_3+s_2s_3,\quad P=s_1s_2s_3.
\]
For **every nonzero rational \(A\)** the normalized elliptic quotients are
\[
\begin{aligned}
E_+(A)&:\quad Y^2=X^3-ASX^2+A^2QX-A^3P,\\
E_-(A)&:\quad W^2=T^3+AQ T^2+A^2SP T+A^3P^2.
\end{aligned}
\]
All the following integers are exact:

| Roots | \(S\) | \(Q\) | \(P\) | \(m\) | \(R\) | \(\delta\) |
|---|---:|---:|---:|---:|---:|---:|
| \(273,28,15\) | 75538 | 75376161 | 13146915600 | 21 | -1323 | 82153 |
| \(1518,78,55\) | 2313433 | 21008491416 | 42409009328400 | 66 | -13068 | 2378773 |

The rational 3-isogeny kernel has \(X\)-coordinate \(\rho=AR\), its Vélu function uses \(v=2f'(\rho)\), \(h=f(\rho)\), and its final isomorphism to the opposite quotient is
\[
(T,W)=\left(m^2(X_V-A\delta),\ m^3Y_V\right).
\]
Each identity is polynomial/rational in \(A\). More precisely, \(v=A^2v_0\), \(h=A^3h_0\), and substituting \(X=AZ\) reduces each equality to a polynomial identity over \(\mathbb Q[Z]\) after removing a nonzero power of \(A\). Thus verifying the defining identities over \(\mathbb Q[A,A^{-1}]\) proves them for **all** \(A\ne0\), not just three sampled twists. The standalone \`verify_uniform_three_isogeny.py\` checks all of these identities symbolically, including the differential and degree.

**Corollary (Q-isogenous square, for every twist).** The genus-two Jacobian satisfies
\[
\boxed{J(C_{A,\mathbf r})\sim_{\mathbb Q}E_+(A)^2,\qquad
\operatorname{rank}J(C_{A,\mathbf r})(\mathbb Q)
=2\,\operatorname{rank}E_+(A)(\mathbb Q).}
\]
Indeed \(J\) is \(\mathbb Q\)-(2,2)-isogenous to \(E_+\times E_-\), and \(E_-\) is \(\mathbb Q\)-3-isogenous to \(E_+\). This rank equality is unconditional **as a relation** and does not assign a numerical rank to an individual twist. The source elliptic \(j\)-invariants are
\[
j_{\mathbf r=(273,28,15)}
=\frac{26031421522845051769}{5797789779600},\quad
j_{\mathbf r=(1518,78,55)}
=\frac{26729925166733144545311409}{184733644634510400}.
\]
Both are nonintegers. Since a CM elliptic \(j\)-invariant is an algebraic integer, neither curve has complex multiplication. Consequently, for these two families
\[
\operatorname{End}_{\mathbb Q}^0(J(C_{A,\mathbf r}))\simeq M_2(\mathbb Q)
\]
as rational endomorphism algebras: isogenies transport endomorphisms over \(\mathbb Q\), and \(E_+(A)\) has rational endomorphism algebra \(\mathbb Q\).

This is the new structural target for the unresolved point lists: a rank bound for **one** rational elliptic curve determines the genus-two Jacobian rank, and the full set of two elliptic Mordell-Weil groups can be represented using one proven basis and finite 3-isogeny quotient cosets. A global Mordell-Weil sieve or other unconditional completeness proof is still required for the original three twists.

## Degree-twelve square isogeny and a uniform six-exponent saturation bound

The preceding structure can be made **integral enough to control the Mordell-Weil image index**. Let \(\alpha:E_+\to E_-\) be the uniform degree-three Vélu isogeny, \(\widehat\alpha\) its dual, and retain the degree-four isogenies
\[
\chi:E_+\times E_-\to J,\quad\psi:J\to E_+\times E_-,
\qquad \chi\psi=[2]_J,\quad\psi\chi=[2]_{E_+\times E_-}.
\]
The maps are dual under the canonical principal polarizations, hence \(\deg\chi=\deg\psi=4\). Define
\[
\Theta:E_+^2\to J,\quad (P,Q)\longmapsto\chi(P,\alpha Q),
\qquad
\Theta':J\to E_+^2,\quad
R\longmapsto(\pi_{+*}R,\widehat\alpha\,\pi_{-*}R).
\]
Then \(\deg\Theta=4\cdot3=\boxed{12}\) and
\[
\boxed{\quad\Theta'\Theta=([2],[6])\quad\text{on }E_+^2.}
\]
Indeed \(\psi\chi=([2],[2])\) and \(\widehat\alpha\alpha=[3]\), proving the displayed diagonal identity.

For an arbitrary \(R\in J(\mathbb Q)\), write \(\psi(R)=(P,Q)\in E_+(\mathbb Q)\times E_-(\mathbb Q)\). Then
\[
[6]R
 =3\chi\psi(R)
 =\chi(3P,3Q)
 =\chi(3P,\alpha(\widehat\alpha Q))
 =\Theta(3P,\widehat\alpha Q).
\]
Consequently,
\[
\boxed{6J(\mathbb Q)\subseteq\Theta(E_+(\mathbb Q)^2),}
\]
so the finite quotient \(J(\mathbb Q)/\Theta(E_+(\mathbb Q)^2)\) is **annihilated by six**. Once a certified full basis for \(E_+(\mathbb Q)\) is available, the image \(\Theta(E_+(\mathbb Q)^2)\) is a known full-rank subgroup of \(J(\mathbb Q)\), with only a finite **2-/3-saturation budget** remaining. Its finite index is at most \(\#J(\mathbb Q)/6J(\mathbb Q)\), controlled by \(6^{2r}\) times the order of rational torsion modulo six, where \(r=\operatorname{rank}E_+(\mathbb Q)\). The exponent-six statement is unconditional and uniform in \(A\ne0\), although a numerical index, torsion basis and rank for a specific twist remain to be computed.

For **exclusion** of rational curve points, it remains valid (and computationally simpler) to work in the entire product of elliptic Mordell-Weil groups, which is a necessary superset. For a **complete Jacobian Mordell-Weil sieve**, \(\Theta\) and its six-exponent bound give a concrete bounded saturation search rather than an unknown index. Neither observation establishes termination of the three point problems by itself.

### Constructive dual map and a checked tripling identity

The dual 3-isogeny \(\widehat\alpha:E_-\to E_+\) also has a rational Vélu formula, removing an otherwise implicit step from \(\Theta'\) above. Define \(R_-\) and \(\delta_-\) by

| Branch roots | Reverse 3-kernel \(X_-=A R_-\) | Reverse translation \(A\delta_-\) | Reverse differential factor |
|---|---:|---:|---:|
| \(273,28,15\) | \(A\cdot 9937200\) | \(A\cdot(-125062161)\) | \(63\) |
| \(1518,78,55\) | \(A\cdot 3245256300\) | \(A\cdot(-37234772916)\) | \(198\) |

Use the same Vélu expressions \(X_V,Y_V\) on the **opposite** quotient \(E_-\), now with kernel abscissa \(A R_-\). The exact rational isomorphism back to \(E_+\) is

\[
\widehat\alpha(X_-,Y_-)
=\left(\frac{X_V-A\delta_-}{(3m)^2},
       \frac{Y_V}{(3m)^3}\right).
\]

The checker \`verify_dual_three_isogeny.py\` confirms the reverse target equation in the polynomial ring over \(\mathbb Q[A,A^{-1}]\), and confirms that its differential pullback is \(3m\) times the original \(E_-\) differential. It independently composes the two rational \(X\)-maps at \(A=1\) and verifies **identity with the exact duplication-and-addition formula for \(X([3]P)\)**. Since every coefficient and each map is homogeneous in \(A\) after \(X=A T\), that rational-function identity holds for all \(A\ne0\). The differential factors \((1/m)(3m)=3\) select \([3]\), not \([-3]\). Hence \(\widehat\alpha\alpha=[3]_{E_+}\) and \(\alpha\widehat\alpha=[3]_{E_-}\) as claimed.

Both \(\Theta\) and \(\Theta'\) are now explicit rational maps on the elliptic/Jacobian correspondence. Their degrees, rational isogeny cosets, and index-six annihilator supply an executable starting point for **synchronized Mordell-Weil coefficient sieving** on the original three curves. In contrast, a purely geometric \(j\)-invariant match would not furnish this rational certificate.

## S3 symmetry, the modular parameter, and rational 3-torsion characters

There is a conceptual explanation for the rational 3-isogeny. Both root triples are stable under the rational order-three projectivity
\[
R(z)=\frac{m(z+3m)}{m-z},
\quad
m=21\text{ or }66.
\]
The **full curve lift**, for every \(A\ne0\), is the order-three automorphism
\[
\boxed{\rho(z,y)=
 \left(R(z),-\frac{8m^3}{(m-z)^3}y\right).}
\]
The exact sextic identity is
\[
(m-z)^6\,\prod_{j=1}^3(R(z)^2-r_j^2)
  =(8m^3)^2\prod_{j=1}^3(z^2-r_j^2).
\]
The minus sign in the \(y\)-lift matters: the displayed Möbius matrix has cube \(-8m^3 I\), and with the indicated sign the \(y\)-lift also cubes to identity (rather than to the hyperelliptic involution). Reflection \(\sigma(z,y)=(-z,y)\) satisfies \(\sigma\rho\sigma=\rho^{-1}\), including on \(y\). Thus **\(S_3\) acts rationally on every member of each family**. Together with the central hyperelliptic involution, there is a subgroup \(C_2\times S_3\) of the rational automorphism group. This symmetry was already a theme of the earlier reflected-frontier work; the present exact checks link it directly to the uniform Vélu isogenies.

On the branch points, the two length-three cycles are
\[
(273,-28,15),\quad(-273,28,-15)
\]
or
\[
(1518,-78,55),\quad(-1518,78,-55).
\]
The pair of quotient \(j\)-invariants also has the standard \(X_0(3)\) parameterization
\[
j_+=\frac{(t+27)(t+3)^3}{t},
\qquad
j_-=\frac{(t+27)(t+243)^3}{t^3},
\qquad
t=\left(\frac{r_1-r_2+r_3}{m}\right)^2.
\]
Here \(t=(260/21)^2\) for the first family and \(t=(1495/66)^2\) for the second. These equations are checked in exact rationals, and the rational isogeny is independently proved by the Vélu maps above (a \(j\)-pair alone would not establish its field of definition).

**Exact kernel character.** The \(E_+(A)\) 3-torsion kernel generator can be written over a specified quadratic field:
\[
\begin{array}{c|c|c}
\text{branch roots}& X(P)&Y(P)\\ \hline
(273,28,15)&-1323A &\pm75852A\sqrt{-43A}\\
(1518,78,55)&-13068A &\pm2317392A\sqrt{-133A}
\end{array}
\]
The identity \(f(X(P))=Y(P)^2\) holds for every \(A\ne0\). At \(A=1\), each 3-division polynomial factors as **one linear factor and one irreducible cubic** over \(\mathbb Q\); scaling \(X\mapsto AX\) preserves this fact. Hence the existence of a rational nontrivial 3-torsion point is equivalent to the indicated character being trivial:
\[
\boxed{E_+(A)(\mathbb Q)[3]\ne0
\iff -43A\in\mathbb Q^{\times2}}
\]
for shape 18, and similarly \(\boxed{-133A\in\mathbb Q^{\times2}}\) for shape 7. The three open original twists have **nontrivial** kernel characters; the isogenies nevertheless exist over \(\mathbb Q\) because their **subgroups** are Galois-stable. These explicit quadratic characters identify the additional arithmetic input for a 3-isogeny descent.

The source-level symbolic script \`verify_s3_torsion.py\` checks the group identities, branch cycles, six-factor sextic equation, \(X_0(3)\) parameters, irreducible cubic factors and both kernel squareclasses. No genus-two point completeness is inferred.

## December 9 closure and bounded census

The three residual **rational** twist point lists **are now complete at all heights**. See [RESIDUAL_POINT_LISTS_THEOREM.md](RESIDUAL_POINT_LISTS_THEOREM.md), the standard-library exact [2-Selmer and height verifier](certify_residual_completion.py), the independent [height Bézout receipt](height_bezout.json) and the [pinned CRT gap receipt](height_gap_certificate.json). The complete preceding height-gap archive was separately replayed from its exact SHA-256 source: 129,545,136 two-cover assignments, 96,768 CRT lattices and zero nonbranch squares within the required height boxes. The three new 2-Selmer dimensions are all 3, so all elliptic quotient ranks are at most one; exact abscissa height ceilings 98,860,336, 2,402,813,982, 2,402,813,982 are far below the respective checked gaps. Each curve has exactly its six rational Weierstrass points. The original 21-of-24 panel thus becomes **24/24**, assuming the already established first 21 entries.

An independent bounded survey of **196 signed squarefree parameter inputs** on the same two root triples also gives **60 additional complete six-point lists** by exact rank-zero 2-Selmer certificates and good-prime torsion reduction. See [RANKZERO_TWIST_CENSUS.md](RANKZERO_TWIST_CENSUS.md), [census generator](build_rankzero_census.py), [separate verifier](verify_rankzero_census.py) and [60-result summary](rankzero_census_summary.json). One exceptional twist (shape q=13, A=-43) has twelve rational elliptic torsion points including 3-torsion; all its nonbranch torsion abscissae fail the required rational-square test. No rank-completeness claim is made for the other 136 survey inputs, and no arbitrary number-field list or general effective Mordell algorithm follows.

Fast integration commands from this directory:

    python certify_residual_completion.py
    python build_rankzero_census.py
    python verify_rankzero_census.py

The fast residual checker validates the **archived** CRT receipt in this PR; it does not itself redo the 129-million-assignment enumeration. Replay the complete separately archived Crest-Root-Residual-Height-Gap.zip with bash replay.sh and its displayed source SHA-256 for full independent regeneration before publication. All new rational-point results remain in a review-only draft pull request, not merged into main.
