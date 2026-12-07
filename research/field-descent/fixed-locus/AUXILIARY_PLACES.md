# Six completed quadratic targets by local square classes

Let $K=\mathbf Q(\sqrt d)$. With $v=A/B$, use the six homogeneous forms in this order:
$$
 A-sB,\quad A+(s-1)B,\quad sA-B,\quad (s-1)A-sB,\quad (s-1)A+B,\quad sA+(1-s)B.
$$
Write them as $L_0,\ldots,L_5$. The curve has affine equation $w^2=c\prod_i L_i(v,1)$. Its quintic chart uses $x=1/(v-s)$. The six simple roots are rational branch points.

The published two-character covering collection bounds the possible global square classes of $L_i/L_5$ away from those six roots. Its finite projective point conclusions for a path use torsion pullback, rational rank computations and conjugate intersections. We regenerated that collection for each target by two independent enumerations using the same local arithmetic, and reran the torsion, conjugation and rational-abscissa stage. Every residual path in the following table has empty local image at the indicated place. This supplies the missing implication without a hypothesis on higher-rank height equations.

| $(s,d,c)$ | Paths before torsion and conjugation | Residual paths | Sufficient place $(q,\sqrt d\bmod q)$ | Local five-tuples allowed | Distinct residual images | Projective $K$-points |
|---|---:|---:|---|---:|---:|---:|
| $(13,3,-3)$ | 99 | 12 | $(157,72)$ | 7 | 3 | 12 |
| $(13,-3,-1)$ | 129 | 6 | $(61,27)$ | 13 | 3 | 12 |
| $(13,-1,-1)$ | 189 | 6 | $(73,27)$ | 15 | 1 | 18 |
| $(13,13,-13)$ | 123 | 12 | $(61,14)$ | 13 | 3 | 12 |
| $(15,13,-13)$ | 15 | 6 | $(211,60)$ | 7 | 6 | 12 |
| $(18,7,2)$ | 36 | 6 | $(53,22)$ | 10 | 3 | 6 |
| same target, independent place | 36 | 6 | 17, inert | 10 | 3 | 6 |

The place $(157,72)$ is a degree-one place of the quadratic computational field $K=\mathbb Q(\sqrt3)$, since $72^2-3=33\cdot157$. The other root is 85. As $157\equiv5\pmod8$, 2 is a nonsquare modulo 157. Each of those two places is inert and unramified in $L=K(\sqrt2)$, with residue degree two over $\mathbb Q$. The local squareclass calculation is over $K$. The complementary character ranks and the Jacobian torsion calculation transfer the complete list to the three census seeds over $L$. The verifier checks the splitting polynomial directly. [Arithmetic check](fixed_trace.py).

All the allowed and projected sets in a given row are disjoint. The displayed numbers count tuples of local square classes. Branch-point coordinates have a zero form, so we count the six branch points directly. Every remaining point has abscissa in $\{-1,1/2,2\}$ for the four $s=13$ targets and the $s=15$ target. The Gaussian case additionally has $v\in\{0,1,\infty\}$. Each listed nonbranch abscissa supports both signs. For $(18,7,2)$ the six branch points give the entire list. The exact quintic finite abscissae appear under `finite_x` in `auxiliary_witnesses.json`.

## The local criterion

Let $q$ be an odd unramified rational prime of $K$, and choose a place. For a nonzero element $t$ its local square class is the pair consisting of $v(t)\bmod 2$ and the quadratic character of its normalized unit. The verifier encodes these as the low and high bits of an integer. Products add the bits modulo two. At an inert prime the quadratic character of a nonzero residue equals the Legendre symbol of its norm to $\mathbf F_q$, by Euler's criterion. At a split prime evaluate with the chosen Hensel lift of $\sqrt d$. For an integral element $a+b\sqrt d$, with $b\ne0$, precision $v_q(a^2-db^2)+1$ suffices at either split embedding because the sum of the two nonnegative valuations is the valuation of the norm.

Choose integral projective coordinates primitive at the place. Cover every coordinate by the chart $(z,1)$, or by $(1,z)$ with $q\mid z$. On a cell modulo $q^n$, every form nonzero modulo $q^n$ has constant square class. When at most one form is undetermined, the square class of $c\prod L_i$ forces its value. With no undetermined form the same equation is a rejection test. Taking differences against the last class gives a necessary five-tuple for every global nonbranch point in that cell. This includes points arbitrarily close to branch points. With two or more undetermined forms enumerate every next residue digit, including all $q^2$ digits at inert places. Distinct linear forms have nonzero determinant, so a primitive pair cannot make two forms divisible by $q^n$ when $n$ exceeds the valuation of their determinant. This proves termination and bounds a second verifier: enumerate the complete projective line over the quotient ring to depth $1+\max_{i<j}v_q(\det(L_i,L_j))$. The two methods produce exactly the same allowed set at each of the seven places in the table, including 157 and 211 at colliding branch residues and the independent inert-17 test for $(18,7,2)$.

At a good place all determinants are units and $q\nmid 2c$. Each global basis element has zero valuation outside its support. One may retain only the unit bit and stop the enumeration once 16 possible sign vectors appear: the product of the five ratios equals $c$ modulo squares. At a branch residue the single undetermined form has a unit linear coefficient in the local chart. Varying its value with even valuation and prescribed unit character gives a lift of every allowed tuple there. In a nonbranch residue all unit classes lift. When the sets are disjoint there are no global points on those paths.

For instance, in the Gaussian target all six residual paths map to the all-square tuple at the embedding $\sqrt{-1}\mapsto27\pmod {73}$. The 74 projective residues, including the six branch residues treated by the product equation, miss that tuple. All six known rational special abscissae give admitted tuples instead. For $(13,-3,-1)$ the six residual paths give the three binary masks 3, 20, 23 at $q=61$, with bit $i$ marking a nonsquare ratio $L_i/L_5$. None occurs. PARI's path indices can change when S-unit bases change. The replay passes the exact path masks and the exact basis from the same descent into the new local calculation.

## A finite ceiling for good-prime square-class sieving

Fix one global path with nonzero representatives $h_i$ of the five ratio classes. The replay proves that $c\prod_i h_i$ is a square in $K$ by exact root extraction. The product of the five ratios is $\prod_i L_i/L_5^6$, so simultaneous square roots on this cover supply the required sextic ordinate. Over an algebraic closure the cover adjoining square roots of $(L_i/L_5)/h_i$, for $0\le i<5$, has degree 32. Every nonempty product has odd valuation at one of its selected roots, which proves square-class independence. Each of the six branch places has inertia order two, including the common pole where every radicand has odd valuation. Over an algebraically closed residue field of odd characteristic all the unit parts are local squares. Riemann–Hurwitz gives
$$
 2g-2=-2\cdot32+6\cdot16=32,\qquad g=17.
$$
At every odd residue place where the six roots stay distinct and the twist representatives can be scaled to units, the same construction has smooth good reduction. Away from the roots it is étale. At a branch, choose a local parameter and take its square root, with the other unit square roots étale. The pole uses the ratios between the radicands to leave one ramified square root. This also shows that the reduction is geometrically connected. Hasse–Weil gives at least $Q+1-34\sqrt Q$ residue points for residue cardinality $Q$. For $Q>1156$ this is positive. Smooth lifting gives a local point, and varying its local parameter avoids the finitely many branch fibres. Thus this **individual square-class-cover test** has a finite ceiling on useful good residue norms. The statement concerns the existence of a local point on each individual cover. Synchronizing reduction data with an independent Mordell–Weil condition is a different test and can carry information at larger norms.

## Replay

Use Python 3.12 with cypari2 2.2.4, PARI 2.17.2, and SymPy, from a clean checkout. Assertions must be enabled.

```sh
python replay_auxiliary.py --json replay.json
python replay_auxiliary.py --frontier --json frontier.json
```

When the scripts are outside the checkout, append `--field-descent PATH/TO/research/field-descent`. The verifier expands the two archived rational inputs in a temporary directory and leaves the source tree untouched. The rational-abscissa stage uses the earlier published rational census or covering certificates where available. The new local verifier uses integer and rational operations. Every sufficient witness is checked both by a recursive local partition and by exhaustive quotient-ring enumeration. The program also checks every supported rational special abscissa against the computed local image. No height sample, fitted numerical rank or probability enters the six closures.

The frontier command first omits the two normalized targets at the December 3 checkpoint and the six normalized targets completed by the later recovered campaigns. It replays the old arithmetic for all 21 remaining normalized targets. For the six new closures it uses their sufficient witnesses. For the other residual paths it enumerates all odd unramified good places outside the support up to norm 1156 and the previously valuation-only odd unramified support places. The remaining arrays are necessary conditions. The five cases with empty nonrational path lists already had a missing rational twist, which remains a separate proof obligation in this computation.

## Nineteen geometric orbits and fifteen joint orbits

Across the 21 normalized targets, 207 residual nonrational covering paths enter this stage. The auxiliary places exclude 102. The remaining 105 paths form 19 orbits under the order-three rotation and the reflections, and **15 orbits** after also using quadratic conjugation. Thus a later nonrational proof needs at most 15 path representatives across these ten targets. Separate rational-twist obligations persist where recorded. The counts are path counts, not counts of curve points or residue discs.

| $(s,d,c)$ | Paths left | Orbit sizes under $S_3\times\mathrm{Gal}(K/\mathbf Q)$ |
|---|---:|---|
| $(5,2,1)$ | 6 | 6 |
| $(4,-1,-1)$ | 6 | 6 |
| $(10,-1,-1)$ | 6 | 6 |
| $(11,-1,-1)$ | 12 | 6, 6 |
| $(16,-1,-1)$ | 3 | 3 |
| $(16,2,1)$ | 6 | 6 |
| $(3,13,-13)$ | 3 | 3 |
| $(5,13,1)$ | 3 | 3 |
| $(13,-7,-10)$ | 48 | 12, 12, 12, 12 |
| $(15,5,1)$ | 12 | 6, 6 |

To verify this action, append the trivial sixth mask to the five ratio masks and denote the result by $(a,b,c',d',e,f)$, with $f=0$. For $t$ the class of $-1$, the rotation $(A,B)\mapsto(B,B-A)$ gives $(f,d'+t,b,c',a+t,e)$. The reflection $(A,B)\mapsto(B-A,B)$ gives $(b,a,f,e,d',c')$ up to a common sign. Normalize each by adding its last coordinate to all six; addition is modulo squares. Both substitutions are checked as identities of integer linear forms. For conjugation the verifier solves for the conjugated S-unit generators in the given basis using split-prime quadratic characters. Full column rank determines a unique proposed binary matrix. Exact number-field square roots certify every column. Conjugation commutes with the rational substitutions, giving elements of order dividing six on the masks, including the product of conjugation and the rotation. Exhaustive orbit construction checks that each orbit stays within the remaining paths. In particular the 48 unsolved paths at $(13,-7,-10)$ amount to four joint representatives. A proof for each of those representatives can be transported to its entire orbit.
