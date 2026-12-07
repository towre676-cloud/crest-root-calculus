# Rational torsion traces force a reflection on five quadratic targets

Write $K=\mathbb Q(\sqrt d)$, $w=\bar v$ and $v=s+1/x$ in the binary-sextic chart. For each target below, **every nonrational abscissa satisfies one of three equations**, with its equation determined by the squareclass path. The numbers count paths, not abscissae.

| $(s,d,c)$ | Total paths | $v+w=1$ | $vw=1$ | $vw=v+w$ | Rational torsion orders used | Outstanding rational scale |
|---|---:|---:|---:|---:|---|---|
| $(3,13,-13)$ | 15 | 1 | 1 | 1 | 8 | $-13$ |
| $(5,13,1)$ | 15 | 1 | 1 | 1 | 8 | $13$ |
| $(4,-1,-1)$ | 24 | 2 | 2 | 2 | 8 | none |
| $(10,-1,-1)$ | 189 | 2 | 2 | 2 | 4 | none |
| $(11,-1,-1)$ | 60 | 4 | 4 | 4 | 4 and 8 | none |

**Trace calculation.** The canonical quadratic descent and the independent affine-linear enumeration give the same paths. The original finishing step produces only rational abscissae on the paths already resolved. For each remaining path the verifier checks the squareclass of every four-form product used and proves a zero rational rank upper bound on the selected character curve. Its roots $e_1,e_2,e_3$ are rational, and the map has the shape $X=L/(av+b)$. For a character twist by $d$ this formula uses the roots and numerator multiplied by $d$. Both models are isomorphic over $K$.

Let $P$ be a lift to this elliptic curve. A nonrational $v$ gives distinct abscissae $X,\bar X$, since the fractional-linear map is invertible. The line $H$ through $P,\bar P$ is then a nonvertical rational line, and $T=P+\bar P$ belongs to the finite rational torsion group. The third intersection has abscissa $x(T)$. For each cubic root $e_j$, evaluating the chord equation gives
$$
 H(e_j)^2=\operatorname{Norm}_{K/\mathbb Q}(X-e_j)\,(x(T)-e_j).
$$
Here $X-e_j$ is a rational constant times $\ell_j/\ell_0$, where $\ell_0$ is the first form of the selected quartet and the remaining forms are $\ell_j$. The rational squareclass of this norm is therefore the one prescribed by the path. At each $e_j\ne x(T)$ keep only torsion points satisfying the displayed squareclass identity. The verifier enumerates every rational torsion point and checks that precisely one finite point $T=(h,0)$ survives for each quotient used.

Put $\Delta=\prod_{e_j\ne h}(h-e_j)$. Translation by $T$ gives $(X-h)(\bar X-h)=\Delta$. Clearing the two denominators gives a polynomial in $vw,v+w,1$. Its primitive coefficient vector is exactly one of $(0,1,-1),(1,0,-1),(1,-1,0)$. All applicable quotient witnesses on each path yield the same reflection. The other roots, rational abscissae and poles were accounted for in the original covering calculation. These equations constrain the surviving paths. Determining how many nonrational abscissae each contains requires further arguments.

**All inert primes.** The three equations say $\bar v=1-v,1/v,v/(v-1)$, respectively. All three are automorphisms of $\mathbb P^1$ over $\mathbb Z$. At an inert prime $p>3$ conjugation reduces to Frobenius on $\mathbb F_{p^2}$. If $v$ reduces into $\mathbb P^1(\mathbb F_p)$, its reduction must therefore be fixed by one of these reflections. The first has fixed points $1/2,\infty$, the second has $1,-1$, and the third has $0,2$. Consequently a nonrational global abscissa can occupy a rational residue disc only at one of
$$
 \infty,\quad \tfrac12,\quad 1,\quad -1,\quad 0,\quad 2.
$$

In particular, for every inert $p\equiv1\pmod 3$ the two order-three fixed residues $u^2-u+1=0$ are excluded for nonrational abscissae. At the five finite reflection-fixed residues the polynomial has values $3/4,1,3,1,3$ in the order $1/2,1,-1,0,2$. This covers $8,12$ at 19 and $6,26$ at 31 for all five targets. Reduction uses the projective-line symmetries and the global trace equations, so collisions of branch factors at a prime do not affect this corollary. It does not count compatible height right-hand sides. The separate rational-scale obligations in the table persist under this argument.

Run `python reflection_traces.py` from this directory with assertions enabled. The script calls the upstream exact coverings, enumerates the torsion traces and checks every displayed path count. [Reproducible verifier](reflection_traces.py)
