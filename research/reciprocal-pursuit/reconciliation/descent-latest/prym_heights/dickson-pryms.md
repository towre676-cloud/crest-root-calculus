# Real multiplication and five exact endomorphism certificates in a marked cubic tower

Let \(D_n(z+z^{-1})=z^n+z^{-n}\), let \(k=3^j\) with \(j\ge1\), and let \(d\in\mathbf Q\setminus\{-2,2\}\). Write \(C_{k,d}\) for the smooth projective curve

\[
 w^2=(s^2-4)(D_k(s)-d).
\]

There is a cubic mark \(C_{3k,d}\to C_{k,d}\) above infinity. Its connected Prym \(P_{k,d}\), the identity component of the kernel of the norm on Jacobians, has dimension \(k\). The shifted family has the following properties.

1. At every level the real cyclotomic field \(F_k=\mathbf Q(\zeta_{6k}+\zeta_{6k}^{-1})\) acts on \(P_{k,d}\) over **that same field**. Its degree is \(k\). This supplies an odd-degree totally real field over which the Prym is of GL₂-type, allowing the application of Alpöge’s effective Shafarevich theorem.
2. For \(d=6\) and \(k=3,9,27,81,243\), the full geometric endomorphism algebra is exactly \(F_k\). These are absolutely simple non-CM Pryms. The original handoff establishes the case \(k=3\). The proof here includes an independent certificate for it and extends the calculation by four levels.
3. For \(d=6\) at **every** level the complete rational-point set on the input curve is \(\{\infty,(-2,0),(2,0)\}\). In the displayed coordinate the sharp finite height bound is \(h(s)\le\log 2\), where \(h\) is the usual absolute logarithmic height. The point proof works regardless of the Jacobian ranks of the higher stages.

## The points and the mark

The cubic morphism sends \((u,v)\) to \((D_3(u),(u^2-1)v)\). The identity \(D_3(u)^2-4=(u^2-4)(u^2-1)^2\) verifies substitution. The critical values of \(D_k\) are among \(\pm2\), as follows by differentiating the defining identity in \(z\). The hyperelliptic polynomials are squarefree for the stated \(d\). Their genera are \((k+1)/2\) and \((3k+1)/2\). The sole points at infinity and the pole order of the base coordinate give index three there. Riemann–Hurwitz leaves no further ramification.

Define \(S_{k-1}(z+z^{-1})=(z^k-z^{-k})/(z-z^{-1})\). Substitution of \(T=D_k(s)\) and \(V=S_{k-1}(s)w\) maps \(C_{k,6}\) to \(V^2=(T^2-4)(T-6)\). Under \(X=(T-2)/4,\ Y=V/8\) this is \(Y^2=X^3-X\). For completeness, the rational 2-isogeny descent images on this last curve and its partner \(y^2=x^3+4x\) have orders two and two. The first consists of the squareclasses \(\{1,-1\}\) by the signed-squarefree-divisor bound, realized at the origin and the point of abscissa zero. The second consists of \(\{1,2\}\) by positivity and the point \((2,4)\). The rank formula gives rank zero, and good reduction at 3 and 5, with group orders 4 and 8, bounds all the torsion by the four visible points. Thus a finite rational \(s\) must have \(D_k(s)\in\{-2,2,6\}\). These polynomials are monic over \(\mathbf Z\), so \(s\in\mathbf Z\). For \(|s|\ge3\), \(|D_k(s)|\ge D_3(3)=18\) using the real parameter \(z\) of absolute value greater than 1. Of the five remaining integers, zero has \(D_k(0)=0\). At \(s=-1,1\) the square values required are 12 and 24 respectively, as \(D_k\) restricts to \(D_3\) there. The two endpoints and infinity give precisely the stated three points.

## Real multiplication over its real field of definition

Put \(N=6k\), and let \(\xi\) be a primitive \(N\)-th root of unity. On

\[
 Z:\ y^2=x(x^{6k}-dx^{3k}+1)
\]

use \(\gamma(x,y)=(\xi^2 x,\xi y)\), \(b(x,y)=(x^{-1},-y/x^{3k+1})\), and \(a=\gamma^{2k}\). The identity \(b\gamma b=\gamma^{-1}\) shows that \(a,b\) generate the dihedral group of order six. With \(h=y/x^{(3k+1)/2}\) one has \(h^2=x^{3k}+x^{-3k}-d\). The functions \(u=x+x^{-1},\ v=h(x-x^{-1})\) give the quotient by \(b\). The functions \(s=x^3+x^{-3},\ w=h(x^3-x^{-3})\) give the quotient by the full group. Recovering \(x\) from \(u\) and then recovering \(y\) identifies the first quotient. The cubic identity gives the second. In particular the cubic mark has geometric monodromy \(S_3\).

The regular differentials \(x^{i-1}dx/y\), \(1\le i\le3k\), have \(\gamma\)-exponents \(t=2i-1\); \(b\) exchanges \(t\) and \(-t\) modulo \(N\). The \(b\)-invariants with nontrivial \(a\)-action in the original pair (equivalently the kernel of \(1+a+a^2\)) yield the Prym differentials. These pairs have \(3\nmid t\). The surviving characters are exactly the units modulo \(N\), up to sign. The correspondence \(U=\gamma+\gamma^{-1}\) preserves this space and has distinct eigenvalues \(\xi^t+\xi^{-t}\) for its \(k\) character pairs. Its algebra is the degree-\(k\) field \(F_k\). Formally the correspondences act on the \(b\)-invariant Prym summand up to isogeny, via the pullback and norm maps. The field of correspondence coefficients is contained in \(\mathbf Q(\xi)\), and complex conjugation interchanges the summands defining \(U\). Thus it acts over \(F_k\), a cyclic totally real field of odd degree \(k\).

For an integer \(d\ne\pm2\) and fixed \(k\), good reduction is assured away from the primes dividing \(6k(d^2-4)\): the polynomial upstairs has distinct roots outside these primes; the quotient and Prym also have good reduction there by tame quotient models or by their unramified Tate modules. In particular for \(d=6\), only the primes above 2 and 3 need be allowed. Alpöge’s Theorem 1.1 gives a terminating finite list of all dimension-\(k\) GL₂-type varieties over \(F_k\) with good reduction away from these places. This is a height input for this class of marks. No numerical Faltings-height bound from this algorithm has been evaluated here. Other marks or curves can have different endomorphism fields or fields of definition.

## Why two small reductions suffice

Take a good prime \(p\equiv1\pmod N\), choose a generator \(g\) of \(\mathbf F_p^\times\), put \(\chi(g)=\xi\), and write \(\eta\) for its quadratic character extended by zero. Over the \(z=x^{3k}\) line the equation becomes the cyclic cover

\[
 y^N=z(z^2-dz+1)^{3k}.
\]

It is birational to \(Z\) by \(x=y^2/(z^2-dz+1)\). At zero and infinity the inertia is the full cyclic group, and at the two roots of the quadratic its order is two. A primitive character is nontrivial on all four inertia groups. Hence its compactly supported character trace has no contributions from these branch fibres. The trace formula for this cyclic cover gives the trace of Frobenius on the primitive character eigenspace as

\[
 t_p=-\sum_{z\in\mathbf F_p^\times}\chi(z)\eta(z^2-dz+1)\in F_k.
\]

Equivalently, this follows by taking the primitive-character component of the fixed point counts of Frobenius composed with powers of \(\gamma\). The sign is the sign of \(H^1\). Replacing \(\chi\) by its inverse gives the same sum by \(z\mapsto1/z\). Each primitive character occurs twice in \(H^1(Z)\), once among holomorphic differentials and once among their conjugates. The involution \(b\) identifies the two spaces for inverse characters; their invariant diagonal contributes a two-dimensional eigenspace to the Prym. On this eigenspace the determinant is \(p\). Indeed \(U\) is self-adjoint on the polarized cohomology because \(\gamma\) preserves the polarization, so the eigenspaces for its distinct eigenvalues are pairwise orthogonal and nondegenerate. Frobenius acts on each plane as a symplectic similitude of multiplier \(p\). Thus the full Prym Frobenius polynomial is

\[
 \operatorname{Norm}_{F_k/\mathbf Q}(T^2-t_pT+p).
\]

Write \(\Delta_p=t_p^2-4p\). It is totally negative provided no real Frobenius conjugate is \(\pm\sqrt p\); in the certificates this follows also from \(\sqrt p\notin F_k\), since \(k\) is odd, and the Weil bound. Let \(L_p=F_k(\sqrt{\Delta_p})\). For each good prime in the table the following two certified calculations show that **every positive power of a Frobenius root generates \(L_p\)**.

* At a prime above \(p\), the residue of \(t_p\) is nonzero. The quadratic has one unit root and one root of positive valuation at this place. Their ratio cannot be a root of unity. Consequently no positive power of a root \(\pi\) is real, since \(\bar\pi=p/\pi\).
* Let \(a=1+2k\) in \((\mathbf Z/N)^\times/\{\pm1\}\), of order three, and \(\sigma_a(\xi+\xi^{-1})=\xi^a+\xi^{-a}\). At an auxiliary rational prime splitting completely in \(\mathbf Q(\xi)\), the quotient \(\Delta_p^{\sigma_a}/\Delta_p\) has nonsquare nonzero residue at a specified place. In particular \(t_p\) has trivial stabilizer in the cyclic group of order \(k\), because every nontrivial subgroup contains \(\sigma_a\). Thus \(F_k=\mathbf Q(t_p)\), and \(L_p=\mathbf Q(\pi)\).

For a positive integer \(n\) let \(H=\mathbf Q(\pi^n)\). It is stable under complex conjugation because \(\bar\pi^n=p^n/\pi^n\). Its real subfield \(H^+\) lies in \(F_k\). Since \(\pi^n\) is nonreal, \(H/H^+\) is quadratic. If \(H\) were a proper subfield of \(L_p\), then \(H^+\) would be a proper subfield of \(F_k\). Write \(H=H^+(\sqrt b)\). Then \(L_p=F_k H=F_k(\sqrt b)\), so the squareclass of \(\Delta_p\) would come from \(H^+\) and be fixed by \(\sigma_a\). This contradicts the residue certificate.

The \(2k\) conjugates of each \(\pi^n\) are thus distinct. The centralizer of Frobenius to power \(n\) on an auxiliary Tate module has dimension \(2k\); it already contains the scalars from \(L_p\). Endomorphisms defined over \(\mathbf F_{p^n}\) inject into this centralizer and include the algebra generated by Frobenius. Therefore the full geometric endomorphism algebra in reduction is \(L_p\), and specialization embeds the characteristic-zero algebra into this degree-\(2k\) field.

Choose a second such good prime \(p'\). The absolute discriminant squareclass of \(L_p\) is \(\operatorname{Norm}_{F_k/\mathbf Q}(\Delta_p)\): the factor from the discriminant of \(F_k\) is squared and the relative quadratic trace discriminant has the class of \(\Delta_p\). The two norm residues in the last column have opposite quadratic character at the indicated test prime, so the two degree-\(2k\) fields are nonisomorphic. Every endomorphism over the algebraic closure of the residue field is defined over some finite extension. Hence the calculation controls all geometric endomorphisms, and the absence of idempotents also proves geometric simplicity of each of the two reductions. The characteristic-zero endomorphism algebra contains \(F_k\) and embeds in both fields. Its dimension can only be \(k\) or \(2k\), and the second value has been excluded. A field has no nontrivial idempotent, proving geometric simplicity, and a real degree-\(k\) field gives no complex multiplication in dimension \(k\).

| \(k\) | Good primes | Subfield test primes | Norm test prime | Two norm residues |
|---:|---:|---:|---:|---:|
| 3 | 19, 37 | 109, 19 | 73 | 9, 10 |
| 9 | 109, 163 | 433, 109 | 271 | 207, 124 |
| 27 | 163, 487 | 811, 163 | 1459 | 1264, 1105 |
| 81 | 487, 1459 | 2917, 3889 | 5347 | 3885, 4755 |
| 243 | 1459, 2917 | 2917, 1459 | 52489 | 573, 27451 |

Each pair of reductions also proves the same endomorphism algebra for any rational \(d\) integral at that pair and congruent to 6 at both primes. This applies to endomorphisms; the three-point argument uses \(d=6\). No extrapolation of geometric simplicity to every higher level is needed for the real-multiplication conclusion.

## Exact descent field and a compatible-isogeny obstruction

At the five certified levels for \(d=6\), the minimal field of definition of all geometric endomorphisms is precisely \(F_k\), and \(\operatorname{End}_{\mathbf Q}^0(P_{k,6})=\mathbf Q\). Indeed \(P_{k,6}\) is defined over \(\mathbf Q\). For a Galois element sending \(\xi\) to \(\xi^a\), the endomorphism \(U\) is sent to \(\gamma^a+\gamma^{-a}=D_a(U)\). This is the full usual Galois action on the identified field generated by \(U\). Its kernel fixes \(F_k\) pointwise. Equality of the full geometric algebra with this field now proves the assertion, including the fixed field of rational endomorphisms. The same conclusion holds for rational shifts giving the certified pairs of reductions.

This makes a distinction about isogenies of conjugates arithmetic. In the sense of [von Känel and Kret, equation (1.5)](https://arxiv.org/pdf/2307.06944), a compatible isogeny must intertwine the action of a degree-\(k\) field element by element. Here the variety descends to \(\mathbf Q\), so all its conjugates have their canonical identification with itself. The only degree-\(k\) subfield of its geometric endomorphism algebra is \(F_k\). Every self-quasi-isogeny belongs to \(F_k^\times\). By commutativity an equation \(\mu\,{}^\sigma f=f\mu\) forces \({}^\sigma f=f\). Thus when \(\sigma\) acts nontrivially on \(F_k\), no compatible isogeny exists. This obstruction concerns the specified auxiliary Prym and the specified field-action condition. The odd-degree totally real theorem applies directly over \(F_k\), without imposing that conjugacy condition.

## Height transfer for any ramified cubic mark

For any ramified degree-three map \(\pi:Y\to C\) of smooth projective curves in characteristic zero with \(g=g(C)\), put \(P=\ker(\pi_*)^0\). The addition isogeny

\[
 J(C)\times P\longrightarrow J(Y),\qquad (a,b)\longmapsto\pi^*a+b
\]

has degree exactly \(3^{2g}\). Indeed \(\pi_*\pi^*=[3]\). A nonzero element of the geometric kernel of \(\pi^*\) would give a nontrivial three-torsion line bundle whose connected cyclic étale triple cover becomes trivial on \(Y\). Then \(\pi\) would factor through this étale cover; equality of the two degrees contradicts ramification. Thus \(\pi^*\) is an embedding, its dual norm has connected kernel, and the kernel of the displayed isogeny is the graph of \(-\pi^*\) on \(J(C)[3]\). The standard two-sided stable Faltings-height isogeny inequality gives

\[
 |h_F(J(Y))-h_F(J(C))-h_F(P)|\ \le\ g\log 3.
\]

This converts a known Faltings-height bound for the full Prym into the input needed for the project's finite inversion of the marked Jacobian map. More generally, for marks with a model over a *specified* totally real odd-degree field \(F\), good reduction outside a specified finite set and GL₂-type over \(F\), Alpöge's finite list gives a common bound for \(h_F(P)\). A finite computable list of such fields works by taking the maximum. Covering every point on arbitrary input curves by these marks remains an additional mathematical condition.

## Sources and replay

Cyclotomic correspondences on Dickson hyperelliptic Jacobians have classical precedents, including [Tautz, Top and Verberkmoes (1991)](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/explicit-hyperelliptic-curves-with-real-multiplication-and-permutation-polynomials/7F2D23FEB2A615E091FF19058112AA47). The calculation here identifies the full endomorphism algebra on the specified specialized relative Pryms.

The project starting point is *When a Mordell descent stops*, especially `source/marked.html`, `source/four.html`, `source/noncm.html` and `preceding-reduction.pdf` in `finite-levels-source-and-checks.zip`. For the effective arithmetic theorem see [Levent Alpöge, *Modularity and effective Mordell I*, Theorem 1.1](https://arxiv.org/abs/2109.07917). The exceptional-set and field-of-definition checks above are essential to that application.

Run `python verify_dickson_pryms.py` using Python 3.8 or later. The verifier computes the exact character sums as integer coefficient vectors, specializes at primitive roots in prime fields, checks each prime and squareclass test, checks the exact first Frobenius trace against independent direct point counting at every good prime, also computes the second-power traces directly over the quadratic extensions for the four reductions in dimensions 3 and 9 (respectively −78, −102, −1098 and −2250), and cross-checks the dimension-three polynomial modulo three independent primes. All table entries are finite arithmetic. The passage from those entries to geometric endomorphisms uses the proof above.
