# A six-sheeted modular Belyi cover and an intrinsic branch-root recognition law

**Crest-Root S3 arithmetic interface · 10 December 2026**  
**Status:** exact rational-function identities and a standalone symbolic verifier, independently tested against 97 integer and 150 rational branch triples. This note does not claim historical priority for the classical degree-six modular cover, does not assert an exhaustive classification of genus-two automorphism groups, and does not produce new point lists without the separate height-and-Selmer certificates.

## 1. The modular map and its Galois group

Set

\[
W(q)=\frac{q(q^2-9)}{q^2-1},\qquad
T(q)=W(q)^2=\frac{q^2(q^2-9)^2}{(q^2-1)^2}.
\]

**Theorem 1 (exact Belyi/Galois cover).** The function-field extension \(\mathbb Q(q)/\mathbb Q(T)\) is Galois of degree six with group \(S_3\). The rational degree-six map \(\mathbb P^1_q\to\mathbb P^1_T\) has exactly three branch values and the following ramification:

| Branch value in T | Ramified points q | Index at each | Partition of degree six |
|---|---|---:|---|
| 0 | 0, 3, -3 | 2 | 2+2+2 |
| -27 | \(\sqrt{-3},-\sqrt{-3}\) | 3 | 3+3 |
| infinity | -1, 1, infinity | 2 | 2+2+2 |

**Proof.** The rational transformations

\[
\sigma(q)=-q,\quad R(q)=\frac{q+3}{1-q}
\]

obey \(\sigma^2=R^3=1\), \(\sigma R\sigma=R^{-1}\), and preserve \(T(q)\) identically. They give six distinct automorphisms of the rational-function extension. Since the numerator and denominator of \(T\) are coprime and the rational map has degree six, the extension degree equals six and these automorphisms exhaust it. Also

\[
W'(q)=\frac{(q^2+3)^2}{(q^2-1)^2},\quad
T'(q)=\frac{2q(q^2-9)(q^2+3)^2}{(q^2-1)^3},\quad
T(q)+27=\frac{(q^2+3)^3}{(q^2-1)^2}.
\]

These identify all ramified points, their indices and images; Riemann-Hurwitz checks \(3+3+4=10=2\cdot6-2\). \(\square\)

The defining sextic for a chosen modular parameter \(T\) is

\[
\boxed{\Phi_T(Q)=Q^6-(T+18)Q^4+(2T+81)Q^2-T.}
\]

Its cubic in \(X=Q^2\), \(g_T(X)=X^3-(T+18)X^2+(2T+81)X-T\), has exact discriminant

\[
\boxed{\Delta(g_T)=256T(T+27)^2.}
\]

Thus \(\mathbb Q(\sqrt T)\) is the quadratic resolvent of the generic \(S_3\) extension. The code verifies each identity over \(\mathbb Q(Q,T)\), without numerical factor matching.

## 2. A commuting Fricke involution

**Theorem 2.** The rational map \(J(q)=-3/q\) is an involution that commutes with both \(R\) and \(\sigma\), and satisfies

\[
\boxed{T(J(q))=729/T(q).}
\]

It extends the deck \(S_3\) by a central involution, yielding a rational subgroup \(S_3\times C_2\) of order twelve on the q-line. On the physical branch-parameter interval \(q>3\), the corresponding Fricke representative is

\[
\boxed{q^*=\frac{3(q+1)}{q-3}>3.}
\]

This is an involution with \(T(q)T(q^*)=729\). The three positive normalized branch roots for the genus-two model are

\[
s_1(q)=q,\quad s_2(q)=\frac{q+3}{q-1},\quad s_3(q)=\frac{q-3}{q+1}.
\]

They satisfy, in reverse order,

\[
\boxed{(s_1(q^*),s_2(q^*),s_3(q^*))
=\left(\frac3{s_3(q)},\frac3{s_2(q)},\frac3{s_1(q)}\right).}
\]

Therefore the twist curves \(C_{q,m,A}: y^2=A\prod_i(z^2-m^2s_i(q)^2)\) and \(C_{q^*,m,-A}\) are **explicitly isomorphic over \(\mathbb Q\)**. The map and its inverse are

\[
\boxed{z'=\frac{3m^2}{z},\qquad
 y'=\frac{27m^6}{r_1r_2r_3}\,\frac{y}{z^3}.}
\]

The sextic identity is checked by rational-function cancellation, including the negative twist sign. If the integer-normalizing scales differ, first use the elementary rational rescaling of \(z,y\) by \(m^*/m,(m^*/m)^3\).

For integers \(q\ge4\), both \(q,q^*\) are integers precisely when \(q-3\mid12\). This gives exactly the three unordered pairs \((4,15),(5,9),(6,7)\). The complete 3,724-curve Selmer table confirms the expected comparison \(\dim\mathrm{Sel}_2(q,A)=\dim\mathrm{Sel}_2(q^*,-A)\) for all 294 paired labeled entries; the isomorphism, rather than this finite check, proves the general equality.

## 3. A cubic test for the hidden S3 structure in a split even sextic

Suppose an even squarefree sextic has all six branch roots in \(\mathbb Q\), grouped into opposite pairs \(\pm a,\pm b,\pm c\), with nonzero and pairwise distinct squares. Define

\[
\boxed{\begin{aligned}
K(a,b,c)={}&a^2b-a^2c-ab^2-6abc-ac^2\\
&-b^2c+bc^2.
\end{aligned}}
\]

**Theorem 3 (exact recognizer).** For a suitable signed ordering of the three branch representatives, the sextic belongs to the normalized rational S3 family if and only if \(K(a,b,c)=0\). In that ordering the parameters are uniquely recovered by

\[
\boxed{q=-\frac{3a(b+c)}{2bc+a(c-b)},\qquad
m=\frac{a(b-c)-2bc}{3(b+c)}.}
\]

**Proof.** The two branch equations \(a=mq\), \(b=m(q+3)/(q-1)\), \(c=m(q-3)/(q+1)\) yield the two quadratics in \(q\)

\[
bq^2-(a+b)q-3a=0,\qquad
cq^2+(c-a)q+3a=0.
\]

Their exact resultant is \(-6aK(a,b,c)\). Under the nondegeneracy conditions, a vanishing resultant cannot have \(2bc+a(c-b)=0\), because eliminating the quadratic terms would then force \(3a(b+c)=0\), contradicting \(a\ne0\) and \(b^2\ne c^2\). Hence the common root is exactly the rational \(q\) displayed above, and \(m=a/q\) gives the second formula. Conversely, substitution from the S3 root family makes the two quadratics and the resultant zero. The verification code checks both directions using exact fractions. \(\square\)

This is a source-independent **automatic detector**: factor the even sextic over \(\mathbb Q\), extract its three signed rational root representatives, test the 48 signed orderings if necessary, and recover \(q,m\). A valid witness immediately supplies the rational \(S_3\) curve action, its two elliptic degree-two quotients, the rational 3-isogeny and the degree-12 isogeny \(E^2\to J(C)\) with a cokernel killed by six. A negative result rules out this particular normalized branch-identity representation, not every possible S3 action after an arbitrary projective change of coordinate.

The supplementary executable \`s3_isogeny_certificate.py\` returns the two exact Weierstrass models, forward/dual 3-division kernel abscissae, both Vélu quotient shifts, rational coordinate multipliers, and the two kernel quadratic characters. It directly verifies all cubic-coefficient identities for each input, without trusting a j-invariant coincidence.

## 4. Exact modular invariant and a finite deduplication theorem

The two elliptic quotient invariants are

\[
j_+(T)=\frac{(T+27)(T+3)^3}{T},\qquad
j_-(T)=\frac{(T+27)(T+243)^3}{T^3}.
\]

Set \(U=T+729/T\). Exact expansion gives

\[
\boxed{j_+(T)+j_-(T)=U^3+36U^2-1916U-50976.}
\]

For positive \(T\), \(U\ge54\). The displayed polynomial is strictly increasing for \(U\ge54\): its derivative at 54 is 10,720, and the derivative increases thereafter. Consequently **the unordered j-invariant pair determines \(U\), hence determines the unordered pair \(\{T,729/T\}\)**. Since \(T(q)\) is strictly increasing on \(q>3\), this pair determines \(\{q,q^*\}\) exactly. On the integer grid \(q=4,\ldots,100\), the 97 entries therefore have **94 distinct unordered elliptic j-pairs**, with exactly the three Fricke duplications listed above.

This is a statement about the *marked elliptic-quotient pair*. It is not, without further analysis of curves having additional involutions, a general full genus-two isomorphism classifier.

## 5. Complete specialized Galois and Frobenius rule

For every rational \(T\notin\{0,-27\}\), the splitting field of \(\Phi_T(Q)\) is generated by any root \(q\), since all six roots are its rational S3 transforms. Its group is a subgroup of S3, and therefore one of \(1,C_2,C_3,S_3\).

There is an exact two-bit decision test. Determine (i) whether \(T\) is a rational square and (ii) whether the cubic \(g_T(X)\) has a rational root:

| T square? | Cubic has rational root? | Splitting group | Factor degrees of \(\Phi_T\) over Q |
|---|---|---|---|
| yes | yes | 1 | 1+1+1+1+1+1 |
| no | yes | C2 | 2+2+2 |
| yes | no | C3 | 3+3 |
| no | no | S3 | 6 |

For an unramified odd prime \(p\ge5\), the Frobenius cycle pattern follows from the Legendre symbol of \(T\) and factorization of \(g_T\) modulo \(p\). If \((T/p)=-1\), the sextic has factor degrees 2+2+2. If \((T/p)=1\), it has 3+3 when the cubic is irreducible, and 1+1+1+1+1+1 when the cubic splits. These are the only possible unramified patterns, because S3 acts regularly on six roots.

Examples, verified by exact polynomial factorization:

| T | Group | Sextic factor degrees |
|---|---|---|
| 784/225 | 1 | 1+1+1+1+1+1 |
| 98 | C2 | 2+2+2 |
| 1 | C3 | 3+3 |
| 2 | S3 | 6 |

This supplies a **low-degree exact Galois recognition engine** for specialization surveys. It does not imply that unrelated degree-six polynomials, including other Annular division polynomials, have this S3 group; applicability requires a verified model or rational change of variables to \(\Phi_T\).

## 6. Reproduction and integration boundary

\`verify_belyi.py\` verifies the full function-field identities, branch/discriminant equations, Fricke action, cubic root resultant, j-pair polynomial, and sextic inversion. \`recognize_s3.py\` performs exact Fraction arithmetic on arbitrary rational branch roots. \`test_recognize.py\` checks all 97 integer q examples, 150 rational examples and 500 negative controls. \`s3_isogeny_certificate.py\` directly proves the forward and dual Vélu quotient coefficient identities. \`galois_specialization.py\` implements the group and Frobenius tests, independently cross-checking all predicted factor degrees over Q or Fp. All code is read-only; no external network access is needed.

These results **do not** by themselves raise the number of complete rational-point lists. The q=4 finite rank-one sieve is a separate all-height computation and must not be called complete until the full projective-height box and its exact-square checks have been certified.