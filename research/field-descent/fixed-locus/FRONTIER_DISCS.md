# Cover and conjugation tests in the two rotation discs

Write the genus-two model as $w^2=c\prod_{j=0}^5 L_j(v)$, with
$$
 (L_0,\dots,L_5)=(v-s,v+s-1,sv-1,(s-1)v-s,(s-1)v+1,sv+1-s).
$$
The rotation $v\mapsto1/(1-v)$ fixes the residue classes $8,12$ at 19 and $6,26$ at 31. Both primes are inert for each of $d=-1,13$. The following counts apply separately to **each** of the two listed residue classes, including all its lifts.

## Nonrational abscissae

An unresolved quadratic covering path specifies the five squareclasses of $L_j/L_5$. At every centre in this table all six forms reduce to nonzero elements of $\mathbf F_p$. Every such element is square in $\mathbf F_{p^2}$, so all five path classes must be trivial in the local squareclass group. This checks both valuation parity and the residual unit. A path passing this test can satisfy a further necessary condition on conjugation.

| Normalized target $(s,d,c)$ | Residual paths | 19 after unit test | 19 after trace test | 31 after unit test | 31 after trace test |
|---|---:|---:|---:|---:|---:|
| $(3,13,-13)$ | 3 | 3 | 3 | 3 | 3 |
| $(5,13,1)$ | 3 | 3 | 3 | 3 | 3 |
| $(4,-1,-1)$ | 6 | 0 | 0 | 0 | 0 |
| $(10,-1,-1)$ | 6 | 6 | 0 | 0 | 0 |
| $(11,-1,-1)$ | 12 | 0 | 0 | 0 | 0 |
| $(16,-1,-1)$ | 3 | 3 | 3 | 3 | 3 |

For the last row the split place $53,\sqrt{-1}\equiv23$ first removes six of nine paths, as in the earlier frontier receipt. For $s=10,p=19$ and $s=16,p=31$, some branch points have coincident reductions elsewhere on the curve. The calculation in the two specified discs uses their six nonzero form values. It requires no global good-reduction claim at these two pairs.

On a four-form elliptic quotient whose indicated trace character has rank zero and torsion exactly the four two-torsion points, the two-torsion chord law of `quadratic/finish.py` supplies a list of possible rational Möbius involutions $M$. A nonrational abscissa in that path must satisfy $\sigma x=M(x)$ for at least one of those involutions, independently on each applicable quotient. The list retains precisely the two-torsion labels compatible with the three norm squareclasses. For example, for roots $e_i$, the three classes at label $e_k$ are those of $\delta(e_k-e_i)$ for $i\ne k$, and of $\prod_{j\ne k}(e_k-e_j)$ at $i=k$. Here $\delta=1$ or $d$ according to the trace character. The verifier reproduces these labels and compares them to the norm classes of the appropriate form ratios.

In the quintic coordinate $x=1/(v-s)$ a rational residue $u$ corresponds to $[1:u-s]$, which conjugation fixes in the residue field. A primitive matrix $M=(a,b;c,e)$ can therefore contribute only if
$$
        (a+b(u-s))(u-s)-c-e(u-s)\equiv0\pmod p .
$$
Cross multiplication gives a necessary condition even if the reduction of a matrix degenerates. At $s=10,p=19$ it eliminates all six paths having the required local unit pattern. All three Gaussian rows of shapes 4, 10 and 11 thus have no nonrational abscissa in either rotation disc at either prime. Their rational character lists and the already resolved quadratic abscissae also miss these discs, as checked from the earlier rational-list solver and the source lists. The discs are empty for these three targets. Separate trace arguments cover the two real rows and Gaussian shape 16. The positive counts describe the scope of this particular test.

## Rational abscissae

For a rational $v$ a quadratic-field ordinate requires a rational point on one of the two rational twists. The following table addresses exactly the six missing twist obligations. For twist $t$, the rational cover solver enumerates paths with its real constraint and its local squareclasses at 2, all determinant/support primes, and the primes through 47. Four-form rank-zero quotients with only two-torsion can give only the known branches. There are six paths without such a quotient in each of the six rows. The independent rational squareclass image at every additional good prime $47<p\le1156$ contains all six projected paths in every row. Above that bound the smooth degree-32 cover of genus 17 has a local point by Hasse–Weil and Hensel lifting. This rules out further progress by the unconditioned individual-cover good-prime sieve on these 36 paths. The result still allows point-dependent intersections with other Mordell–Weil conditions.

| Shape $s$ | Missing twist $t$ | Compatible paths per disc at 19 | Compatible paths per disc at 31 |
|---:|---:|---:|---:|
| 3 | $-13$ | 0 | 0 |
| 5 | $13$ | 0 | 0 |
| 6 | $-13$ | 6 | 0 |
| 8 | $-13$ | 0 | 6 |
| 10 | $-13$ | 0 | 0 |
| 17 | $-13$ | 0 | 0 |

For a proof on the whole residue disc take $h=1+\max_{i<j}v_p(\det(L_i,L_j))$. Enumerate $v\bmod p^h$ above the specified centre. At most one form can vanish modulo $p^h$, since two vanishing forms would make their determinant divisible by $p^h$. Every other squareclass is determined by its valuation and unit residue. For a nonbranch point the product of the six form classes must equal the class of $t$, so the sole unknown is forced. When all six are determined, reject any product discrepancy. Divide the six resulting classes by the last one and compare the resulting five classes to each global path. This argument covers every rational lift, including lifts much closer than $p^{-h}$ to a branch. For exact branch points the product has value zero and the points are added separately.

In the shape-6 discs at 31 the exact branches are $\{-1/5,5/6,6\}$ above 6 and $\{-5,1/6,6/5\}$ above 26. In the shape-8 discs at 19 the branches are $\{-1/7,7/8,8\}$ above 8 and $\{-7,1/8,8/7\}$ above 12. These are the only abscissae in the tested discs among the certified source-list entries and completed rational character lists at the preceding checkpoint. The two positive entries for shapes 6 at 19 and 8 at 31 also admit rational witnesses found in the follow-up search. In particular the zeros in those two table entries exclude every additional abscissa while retaining all six branches. For rational-only shapes 10 and 17 the two discs are empty at both primes. A positive count in either table records a compatible path. It supplies neither a point nor a count of height right-hand sides.

## Obstruction to using the archived norm height on the real pair

For either real target let $E_c$ denote the common elliptic projection. On its smooth formal subgroup the archived absolute norm height is
$$
 H_N(P)=\log_p N(\mathfrak n_{X(P)})-\operatorname{Tr}G(z_P).
$$
Here $z_P$ is the formal logarithm, $\mathfrak n$ is the numerator ideal, and $G(z)=O(z^4)$ on the formal subgroup with the estimates in the archived norm-height proof. A single conjugation character occupies one line in $K_p$ under $z$. Any homogeneous quadratic function of $z$ restricted to that line has the form $k\ell(P)^2$ with additive scalar coordinate $\ell$. Its polarized matrix on a pair of points has determinant zero over $\mathbf Q_p$.

The executable uses the rank-two character model $E_t$ with cubic roots $t(s(s-1))^3,ts^3,-t(s-1)^3$. It checks two explicit rational points $G,H$ on each model. Take $U=[m]G,V=[m]H$, then use the twist isomorphism to $E_c(K)$, under which $X=(c/t)X_t$. The abscissae of $U,V,U+V$ are rational. At every bad prime each is smooth, as certified by negative abscissa valuation or a nonzero partial derivative of the projective Weierstrass equation modulo the prime. At the good prime $p$ each belongs to the formal group, with $v_p(X)\le-2$. For $X=a/b$ in lowest terms the numerator ideal has absolute norm $|a|^2$, and $a$ is a $p$-adic unit. The formal correction vanishes modulo $p^2$. Thus
$$
  H_N(P)/p\equiv 2\frac{a^{p-1}-1}{p}(p-1)^{-1}\pmod p .
$$
All numerators come from exact rational group arithmetic. If the three such residues are $h_U,h_V,h_S$, the determinant of the polarized matrix divided entrywise by $p$ is $4h_Uh_V-(h_S-h_U-h_V)^2\bmod p$.

| Shape $s$ | $c$ | $t$ | $p$ | $m$ | $(h_U,h_V,h_S)$ | Determinant modulo $p$ |
|---:|---:|---:|---:|---:|---|---:|
| 3 | −13 | −13 | 19 | 48 | $(7,1,16)$ | 2 |
| 3 | −13 | −13 | 31 | 120 | $(26,20,5)$ | 27 |
| 5 | 1 | 13 | 19 | 48 | $(2,3,0)$ | 18 |
| 5 | 1 | 13 | 31 | 120 | $(16,29,13)$ | 26 |

Each nonzero determinant rules out the proposed homogeneous quadratic factorization of this height on that character subgroup. Accordingly the archived height cannot supply the two-variable analytic chart on the full subgroup by the old interpolation step at either prime for these two rows. This computation concerns that specific height and domain. A different function, a restriction to fewer points, or extra independent global equations require their own verification. The two tables of covering-path counts alone give no bound on $N$, the number of compatible height right-hand sides.

From this directory run `python frontier_discs.py --json /tmp/frontier_disc_results.json` and `python frontier_height_obstruction.py` with PARI and cypari2. The first program reconstructs the quadratic and rational covers, the three-path shape-16 prefilter and the list of known abscissae. Its output can be compared to `frontier_disc_results.json`. The second checks the four determinants, including all smoothness and formality hypotheses. The underlying norm-height definition and correction estimates are in `../../recovered/2026-12-07/inert17-invariant-prime113-two-closures/PROOF.md`. The good-prime ceiling and its smoothness hypotheses are proved in `AUXILIARY_PLACES.md`.
