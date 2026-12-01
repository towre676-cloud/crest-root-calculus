# A three-point tower with no CM factor in any relative Prym

Use the Dickson polynomials \(D_m(z+z^{-1})=z^m+z^{-m}\). For every \(k=3^j\), \(j\ge1\), consider the marked cubic cover \(C_{3k,7}\to C_{k,7}\) from the companion note, where

\[
 C_{k,7}:\quad w^2=(s^2-4)(D_k(s)-7).
\]

**Theorem.** The complete rational-point set is \(\{\infty,(-2,0),(2,0)\}\) at every stage. Every relative Prym has real multiplication over the totally real cyclotomic field of degree \(k\), and has no positive-dimensional geometric CM isogeny factor. In fact the same exclusion holds for the entire Jacobian at each stage. Geometric simplicity in every dimension does not follow from this argument.

## The elliptic quotient has four rational points

Use \(T=D_k(s)\) and \(V=S_{k-1}(s)w\) as in the companion note. The elliptic image has \(V^2=(T^2-4)(T-7)\). Put \(x=T-2\); this is \(E:y^2=x(x+4)(x-5)\), with standard 2-isogenous partner \(E':y^2=x(x^2+2x+81)\).

On \(E\) the signed squarefree representatives for the usual 2-isogeny squareclass map divide \(20\). The three finite rational two-torsion points have classes \(-1,5,-5\). Every remaining class is in the coset of 2, so it is enough to exclude the class 2. It would require coprime integers \(u,v\) solving \(n^2=2u^4-u^2v^2-10v^4\). If exactly one of \(u,v\) is odd, the value modulo 8 is 2 or 6. If both are odd the value is 7. Thus the image has order four.

On \(E'\) the quadratic \(x^2+2x+81\) is strictly positive, so the only possible squareclasses are 1 and 3. Class 3 would give \(n^2=3u^4+2u^2v^2+27v^4\) with \(u,v\) coprime. If neither is divisible by 3 the right side is 2 modulo 3. If \(3\mid v\) it has valuation one. If \(v_3(u)=1\), division by 9 gives a unit congruent to 2 modulo 3. If \(v_3(u)\ge2\), the valuation is three. The case \(u=0\) is also excluded by that last valuation. Thus the image on \(E'\) has order one, giving rank zero via the usual product formula for 2-isogeny descent.

The good reductions at 7 and 11 both have eight points (by direct counting). These exclude odd torsion, including the residue characteristics by using the other reduction. An order-four point would double onto a point of abscissa \(e\in\{-4,0,5\}\); the two differences from \(e\) to the other roots would both be rational squares by the split cubic 2-Kummer map. For \(e=-4\) or 0 one difference is negative, and for \(e=5\) one difference is 5. Hence the full group is the origin and the three finite two-torsion points.

The finite possible \(T\) are consequently \(-2,2,7\). Monicity makes rational \(s\) integral. For \(|s|\ge3\) at these levels, \(|D_k(s)|\ge18\); \(s=0\) has \(T=0\). At \(s=-1,1\) the required squares are 15 and 27. The two endpoints and the unique rational point above infinity exhaust the list. This gives the same sharp finite abscissa height bound \(h(s)\le\log 2\).

## A reduction that excludes every CM factor

Work at 5 where \(7\equiv2\). For every odd \(m\) prime to 5, including every index in the tower, one has

\[
 D_m(s)-2=(s-2)R_m(s)^2,
\]

where \(R_m\) is monic integral of degree \((m-1)/2\). Under \(s=z+z^{-1}\), one can take \(R_m=z^{-(m-1)/2}(z^m-1)/(z-1)\), which is symmetric in \(z,z^{-1}\). Over \(\overline{\mathbf F}_5\) its simple roots are the pairwise distinct values \(z+z^{-1}\) for nontrivial \(m\)-th roots of unity modulo inversion. None is \(2\) or \(-2\) because \(m\) is odd and prime to 5.

The geometric special fibre of the proper odd-degree hyperelliptic model is therefore

\[
 w^2=(s-2)^2(s+2)R_m(s)^2.
\]

At every root of \((s-2)R_m(s)\) there is an ordinary node, since the remaining factor is a unit and the characteristic is odd. The simple branch at \(-2\) and the single point at infinity are smooth. The fibre is irreducible and its normalization has equation \(t^2=s+2\), hence genus zero. There are \((m+1)/2=g(C_{m,7})\) nodes. This flat proper nodal model gives semistable reduction. Resolving a singular total space inserts only chains of rational components and preserves the first Betti number of the dual graph. The identity component of the special fibre of the Jacobian is an extension of the Jacobian of the normalization by the graph torus. The normalization contributes zero, so the Jacobian is completely toric after an unramified field extension splitting the nodes.

Such a Jacobian stays completely toric after finite base extension, and its abelian subvarieties and isogeny quotients are completely toric as well. One can see this via semistable monodromy: toric rank is invariant under isogeny, additive on products, and unchanged after base extension in the semistable case (the monodromy operator scales by the ramification index). After a finite extension a geometric factor has an isogeny complement. Their two toric ranks sum to the full dimension, forcing each to attain its own dimension. A positive-dimensional CM abelian variety has potentially good reduction, hence cannot be such a factor. This proves the assertion for the whole Jacobian as well as for its relative Prym at every stage.

The argument at 5 extends to any integer parameter \(d\equiv2\pmod5\), \(d\ne\pm2\); the separate elliptic descent and rational-point calculation here apply to \(d=7\). Real multiplication follows from the character-pair correspondence in the companion note. It holds independently of the reduction argument.

For the potential-good-reduction theorem used in the last step, see [J.-P. Serre and J. Tate, *Good reduction of abelian varieties*, §5](https://wstein.org/papers/bib/Serre-Tate-Good_Reduction_of_Abelian_Varieties.pdf). The connection between semistable curves, the homology of their dual graphs and the Jacobian is also developed in [T. Dokchitser, V. Dokchitser, C. Maistret and A. Morgan, *Semistable types of hyperelliptic curves*](https://arxiv.org/abs/1704.08338).
