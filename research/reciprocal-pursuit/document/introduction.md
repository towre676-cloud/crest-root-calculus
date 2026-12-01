# Effective height certificates

*Reciprocal geometry, complex multiplication, and a finite moduli test.*

This volume gives complete proofs for two concrete ways to certify a stopping height. The first uses the geometry of canonical heights on an auxiliary elliptic curve. The second certifies that a proposed moduli image avoids the boundary required by a published effective theorem. Both routes give finite, exact searches on their stated input classes.

For the sextic \(C:y^2=x^6-1\), with elliptic quotient \(E:v^2=u^3-1\), the reciprocal argument now gives the small uniform ceilings

\[
\begin{aligned}
h(x)&<1.537 &&\text{if }\operatorname{rank}E(K(i))\le1,\\
h(x)&<1.711 &&\text{if }i,\zeta_3\in L\text{ and }\operatorname{rank}E(L)\le2.
\end{aligned}
\]

Here \(h\) is the absolute logarithmic Weil height. The second theorem applies to \(L=\mathbb Q(\zeta_{24})\): an explicit three-isogeny and the audited rank-one calculation over \(\mathbb Q(\zeta_8)\) prove the required rank two. Neither bound needs a Mordell-Weil generator. A complete point count over \(\mathbb Q(\zeta_{24})\) has not been performed.

The moduli route gives a complementary example over \(\mathbb Q\): a smooth genus-nine curve with a rational point and an exact certificate that its image closure avoids all five cusps. Fan-von Känel's published theorem then supplies an explicit stopping ceiling. Its size is enormous; the proof of finite enumeration is distinct from a practical census.

## Reading guide

1. [Part I: reciprocal bounds and higher rank](#reciprocal-route) proves the rank-one and rank-two constants, supplies an exact Gram-matrix criterion, and identifies the higher-rank escape directions.
2. [Part II: a finite moduli certificate](#moduli-route) proves the closure-safe polynomial test, its eventual success for a fixed successful map, and the positive genus-nine example.
3. [Appendix A: the exact height input](#bezout-appendix) reproduces the duplication and addition Bézout identities and derives their height constants. [Appendix B](#rank-appendix) records the rank-one descent used in the cyclotomic application.

## Current theorem and scope

The higher-rank certificate is an explicit form of the classical Dem'janenko-Manin principle. The moduli certificate is an application of Fan-von Känel's rational-moduli framework. Their inputs include genuine geometric and arithmetic hypotheses; finite exact verification does not establish those hypotheses without the corresponding proof.

**The arbitrary-curve requirement remains open.** To satisfy it, one must prove that every input curve of genus at least two over the prescribed number field eventually admits an adequate certificate, or supply another general effective height mechanism. The results here establish rigorous, usable instances and make that remaining existence theorem precise.

The two research notes are included in full, with mathematical notation typeset consistently. The accompanying verifiers check finite identities, rational inequalities, matrix certificates, and the moduli example; they are independent computational checks, not a formal proof-assistant kernel. References to the original sources are retained at the points where they are used.
