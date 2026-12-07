# New Gaussian points on three open normalized targets

The normalized targets $(4,-1,-1),(10,-1,-1),(11,-1,-1)$ each have six explicit nonrational abscissae over $\mathbf Q(i)$. In each case two ordinates lie above every abscissa. There are two original source rows per shape. Their combined gain over the rational-abscissa lists is **72 explicitly tabulated affine points**. Each original list remains open.

| Shape | Source seeds over $\mathbf Q(i)$ | $t$ | $v=(1+ti)/2$ | Positive normalized $w$ | Paths with a witness | Projective lower bound per source row |
|---:|---|---:|---|---:|---:|---:|
| 4 | 8, 82 | $4$ | $1/2+2i$ | $845/4$ | 6 of 6 | 42 |
| 10 | 10, 22 | $1/3$ | $1/2+i/6$ | $4225/18$ | 6 of 6 | 30 |
| 11 | 186, 229 | $7/2$ | $1/2+7i/4$ | $124579/32$ | 6 of 12 | 30 |

On the normalized model $w^2=-\prod_jL_j(v)$, conjugation on this line gives $\bar v=1-v$. Pair the linear forms under the reflection $(01)(25)(34)$. Direct multiplication gives

$$
 (8w)^2=
 (t^2+(2s-1)^2)
 (s^2t^2+(s-2)^2)
 ((s-1)^2t^2+(s+1)^2).
$$

The three substitutions in the table give exact rational squares. The six abscissae in each displayed orbit are
$v,1-v,1/v,1/(1-v),(v-1)/v,v/(v-1)$. The verifier checks distinctness and both roots of the sextic at all six arguments. Conjugation of the initial representative is already the first branch reflection. Thus the six nonrational abscissae form one orbit under the combined symmetries in each shape. All are away from the rotation-fixed residue discs excluded separately at 19 and 31.

For the path count, the verifier reconstructs the quadratic covering run, independently certifies its path enumeration, and computes the five classes at every displayed abscissa $u$. For each possible mask it tests whether $(L_j(u)/L_5(u))/g_j$ is square in $\mathbf Q(i)$, where $g_j$ is the S-unit product specified by the mask. Exactly one path matches at each of the six abscissae, and the six matched paths are distinct. In shape 11 the other six paths form the remaining orbit of masks. Occupation of a path by a displayed point does not bound the number of other points on that path.

The reduction to a rational parameter also holds as a necessary condition on any other nonrational abscissa in these three targets, up to the branch transformations. For each surviving path a four-form projection gives a rational rank-zero trace character. On the rational twist of that character the program enumerates **all** rational torsion points. Its $X$-coordinate is $L/(av+b)$, so the zero trace would force $v$ rational. For a nonzero trace $T$, the rational chord equation at each cubic root $e$ different from $X(T)$ determines the class of $X(T)-e$ from the norm of the corresponding form ratio. Enumerating the rational torsion with these requirements leaves a single label. [Trace proof](REFLECTION-TRACES.md). In these cases every compatible torsion label has order two. Its translation involution on the projection line, written at the root $h$, is
$$
 X\longmapsto h+\frac{\prod_{e_j\ne h}(h-e_j)}{X-h}.
$$
Conjugating into the $v$-coordinate gives a unique reflection per path, in the set $1-v,1/v,v/(v-1)$. There are equally many paths for each reflection. An $S_3$ rotation conjugates the latter two to $1-v$. The full classification on the open paths therefore reduces to rational solutions of the displayed reflection sextic, with the global path conditions. Since the right side is positive at every finite real $t$, a square root in $\mathbf Q(i)$ is rational. The rational centre $t=0$ and the projective parameter $t=\infty$ belong to the rational-abscissa calculation. A bounded search of the full reflection sextics is a separate, reproducible cross-check.

To pass to the source lists use $x=1/(v-s)$. For both rows of a shape the source quintic is exactly one of the two signs of $\prod_j(a_j+(a_js+b_j)x)$, where $L_j(v)=a_jv+b_j$. The verifier computes all roots $y$ of $y^2=f(x)$ in $\mathbf Q(i)$ for the actual source quintic, and checks the defining equation for each root. It also completes the rational-abscissa contribution from the two rational character lists before including the single point at infinity. The JSON stores each field element as the pair of rational coefficients of $1,i$.

Run `python gaussian_reflections.py --json /tmp/gaussian_reflection_points.json` and compare the receipt with `gaussian_reflection_points.json`. Adding `--search 1000000` searches the full rational reflection sextic through naive projective parameter height 1,000,000. In each case the finite parameters found are $0$ and the two signs of the value in the table. This bounded search supplies no upper bound on the full list.

## Eliminating the other six shape-11 paths

The four paths with $\bar v=1-v$ at shape 11 have the same six norm squareclasses, normalized to the last form: $(1,1,1,37,37,1)$. Put $A=t^2+441$, $B=121t^2+81$, $C=100t^2+144$. The classes of $A/B$ and $C/B$ are $1$ and $37$ by taking the Gaussian norm of $L_0/L_5$ and $L_3/L_5$. The reflection sextic makes $ABC$ a rational square, since it is positive. Consequently $A/37,B/37,C$ are rational squares. For $t\ne0$ this yields rational points on both elliptic curves in the table. Substitution shows that the two cubic values are constant rational square multiples of $t^2(A/37)(B/37)$ and $t^2(B/37)C$ respectively.

| Curve in the form $Y^2=\prod(X-e_i)$ | Roots $e_i$ | $X$ of the projection | Rational point $G$ | Full torsion |
|---|---|---:|---|---|
| $E_0$ | $-53361,-81,0$ | $121t^2$ | $(-51975,1933470)$ | $\mathbf Z/4\times\mathbf Z/2$ |
| $E_2$ | $-161172,-74925,0$ | $111925t^2$ | $(-152100,10319400)$ | $(\mathbf Z/2)^2$ |

Exact two-descent gives rank upper bound one for each curve. To certify that $G$ has odd index modulo torsion, for every rational torsion point $T$ the verifier checks that $G+T$ is finite, has abscissa away from the cubic roots and has at least one nonsquare $X(G+T)-e_i$. A rational double would have all three differences square by the two-descent homomorphism, hence $G$ is primitive at 2 modulo torsion. In particular, for every rational projection there are a fixed coefficient $m\bmod4$ and a fixed global torsion point $T$ such that $P\in mG+T+4E(\mathbf Q)$. This yields at most $32\cdot16=512$ pairs of coefficient and torsion labels for the two curves. Duplicate representatives in these labels are harmless.

For a good prime $q$, enumerate $t\in\mathbf P^1(\mathbf F_q)$, retaining the necessary three square conditions after homogenization. Test the original five path classes at **every** place above $q$ for this same parameter; at a split prime the two places use opposite roots of $-1$. The form values have homogeneous coordinates $L_j\big((B+Ai):2B\big)$ for $t=(A:B)$. At the primes used here their projective roots are distinct. If one form vanishes in the residue field, the product-square identity forces its local class for a nonbranch lift. For each surviving $t$ and elliptic curve enumerate the abscissae of all elements of $mG+T+4E(\mathbf F_q)$, using the complete finite group; $t=\infty$ projects to the elliptic origin. Intersect the pairs of global labels over the primes. This step retains the possibility of independent signs of the two ordinates and allows every multiple of four in the reduction group.

| Stage | Pair counts on the four trace-one paths, sorted |
|---|---|
| Initial | 512, 512, 512, 512 |
| After 13 | 32, 32, 32, 32 |
| After 17 | 8, 8, 8, 8 |
| After 19 | 4, 4, 4, 4 |
| After 41 | 0, 0, 4, 4 |

The signed permutations of the six linear forms carry the two excluded paths through an orbit of six. They are exactly the six paths not occupied by the explicit abscissae. Thus **all three Gaussian shapes now have six nonrational paths remaining, and every remaining path contains a certified point**. Completeness requires controlling the number of points on those paths. Run `python gaussian11_mw_sieve.py` to reproduce the descent, index certificates, finite-group cosets, synchronized local intersections, and orbit comparison.
