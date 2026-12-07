# Fixed loci and complete curve–field lists

The census has **1,031 complete projective lists out of 1,248**. The December 3 proof at `4994880` established 991. The restored passes IV–VII contributed 18 more, each reproduced in a clean replay. Twenty further lists took the count to 1,029. Two torsion traces now complete seeds **103 and 126 over $\mathbb Q(i)$**, with 18 points on each. Of 217 open rows, 12 have two active characters and represent nine normalized targets. The other 205 have three or four active characters. [All 1,248 rows](current_census.json.gz) · [22 lists in original coordinates and current frontier](source_lists.json) · [Reconciliation verifier](source_lists.py) · [Clean replay of the 18 restored lists](RECOVERED_REPLAY.md) · [Gaussian shape-16 proof](GAUSSIAN-16.md) · [December 3 proof](../quadratic/INERT17.md).

| Normalized target $(s,d,c)$ | Source fields and seeds | Projective points per row | Decisive calculation |
|---|---|---:|---|
| $(5,2,1)$ | $\mathbb Q(\sqrt2)$, 9 and 165. $\mathbb Q(\sqrt2,\sqrt3)$, 9, 127 and 165 | 24 | Full binary-sextic isomorphism to shape 3 |
| $(13,-3,-1)$ | $\mathbb Q(\sqrt{-3})$, 20 and 113 | 12 | Split place over 61 |
| $(13,-1,-1)$ | $\mathbb Q(i)$, 45 and 113 | 18 | Split place over 73 |
| $(13,13,-13)$ | $\mathbb Q(\sqrt{13})$, 113 | 12 | Split place over 61 |
| $(13,3,-3)$ | $\mathbb Q(\sqrt2,\sqrt3)$, 39, 90 and 113 | 12 | Place $\sqrt3\equiv72\pmod{157}$ of $\mathbb Q(\sqrt3)$, followed by character descent |
| $(15,13,-13)$ | $\mathbb Q(\sqrt{13})$, 40 | 12 | Split place over 211 |
| $(14,13,3)$ | $\mathbb Q(\sqrt{13})$, 2 | 6 | Four-form quotient of rational twist 39 |
| $(13,-7,-10)$ | $\mathbb Q(\sqrt{-7},\sqrt5)$, 90 | 6 | Two central-value bounds and character descent |
| $(15,5,1)$ | $\mathbb Q(\sqrt5)$, 138 | 12 | Central-value bound on a four-form quotient |
| $(16,2,1)$ | $\mathbb Q(\sqrt2)$, 103 and 176 | 12 | Central-value bound on a four-form quotient |
| $(18,7,2)$ | $\mathbb Q(\sqrt7)$, 237 | 6 | Split place over 53 or inert place over 17 |
| $(16,-1,-1)$ | $\mathbb Q(i)$, 103 and 126 | 18 | Two rank-zero four-form traces force $v+\bar v=v\bar v=1$ |

The field in a normalized target is $K=\mathbb Q(\sqrt d)$. Its normalized sextic is $W^2=cF_s(A,B)$, with $F_s$ the ordered product of the six linear forms in the covering argument. The original seed uses $x=1/(v-s)$ with $v=A/B$. Each quintic has one projective point at infinity. For seed 237, its five finite branch points and infinity exhaust the list.

## Fixed-locus theorem

On a certified coordinate disc, the Taylor remainder and derivative-variation bounds turn a measured Jacobian minor into a bound on the number of global abscissae. For the original loss of one digit, a unit minor suffices on every disc of depth at least two on which the estimates hold. More generally a largest Smith exponent $e$ requires depth greater than $1+e$. Count all compatible **exact** right-hand sides and the fibres of the coordinate used. A symmetry preserving a disc of capacity one fixes any global abscissa in it. The same argument across several places bounds the indices of the cell stabilizers in terms of the single global stabilizer.

At inert primes $p\equiv1\pmod3$ the rotation $v\mapsto1/(1-v)$ and quadratic conjugation preserve each of two rational residue discs. Their product has order six. A nonrational abscissa in either disc has six distinct images there. A proved residual capacity of at most five therefore excludes it. For each of the nine remaining targets the verifier finds such a prime at 19 or 31 and enumerates every depth-two child. The reflection and elliptic trace tests below give exact exclusions in these discs. A height calculation on other discs still needs the chart, its injectivity estimate and an exhaustive count of compatible exact right-hand sides. [Theorem, derivative bounds and proof](THEOREM.md).

There is a concrete alternative-prime certificate on the previously completed target $(5,13,-13)$. At 31, the two rotation-fixed residue discs are 6 and 26. For the three residual nonrational paths of pass VII, each right-hand side forces the square of the anti-invariant digit to be one of $11,24,27$ modulo 31. All three are nonsquares. At 19 each path passes this first-digit test. This new certificate concerns two specific discs and contributes zero rows to the count.

## Transport between shapes 5 and 3

Put $M(A,B)=(A+B,2A-B)$. Direct multiplication gives $F_3(M(A,B))=-F_5(A,B)$. On $C_{5,1}$, the map $(A,B,W)\mapsto(M(A,B),\sqrt2 W)$ therefore lands on $C_{3,-2}$ over $\mathbb Q(\sqrt2)$. Since $M^2=3I$, this is a projective isomorphism. In the opposite direction, in the original quintic charts its abscissa map is $x\mapsto(5x+2)/(-21x-9)$. The verifier checks the homogeneous sextic identity and its square factor for each source pair. It treats both the pole and the image of infinity and recovers every ordinate in the original power basis. Pass V supplies a complete 24-point source list in each field.

The shape symmetry extends to $t=(2s-1)/(s-2)$, for which $F_t(M)=-(3/(s-2))^6 F_s$. The proof permutes the six linear factors. On the 16 census shapes, testing all 120 possible images of an ordered branch triple shows that 3 and 5 are the only distinct isomorphic branch configurations. Every reduced automorphism group has order six. An exhaustive comparison of the 239 then-open rows against the 1,009 earlier complete rows, including restriction from available superfields, gives the five rows in the first line of the table. [Branch isomorphism verifier](branch_isomorphisms.py).

There is also an independent rank certificate. On $E_2:y^2=(x+128)(x-250)(x-16000)$ the missing point is $(496000/47^2,1235520000/47^3)$. Its root differences have square classes $(2,-10,-5)$, outside the torsion image. To reconstruct it, impose $x+128=2a^2$, $x-250=-10b^2$ and cut $a^2+5b^2=189$ with the line through $(3,6)$ of slope $-3/7$. This gives $(a,b)=(624/47,75/47)$ and $x-16000=-5(2640/47)^2$. Split-cubic two-descent gives rank upper bound one on each rational character twist. The two witnesses attain those bounds and the rank of the elliptic quotient over $\mathbb Q(\sqrt2)$ is two. The two normalized formal log coordinates at 11 are 5 and 1. [Rank verifier](rank_witness.py).

## Six complete targets from residual squareclasses

For a nonbranch point, the five ratios $\ell_i/\ell_5$ must represent one of the enumerated global squareclass tuples. The old cover already supplies a complete list of possibilities on the resolved paths. For the six targets below its rational-twist step has no missing list. The new verifier rebuilds the S-unit basis, enumerates the paths in two ways, reruns the preceding torsion and trace tests, and then tests every outstanding tuple against a whole-place upper bound.

At an odd unramified place a nonzero element is a square exactly when its valuation is even and its unit has square residue. Encode those two bits and multiply classes by XOR. At an inert place the residue-square bit is computed by taking the norm to the prime field. Normalize the projective input in one of two primitive charts. On a cell of depth $k$, every form having valuation below $k$ has constant class. If several classes remain unknown, subdivide. If exactly one is unknown, the square condition on $c\prod\ell_i$ forces its class. Discard a cell with determined incompatible product. Take all resulting five ratio classes, including all possible near-branch limits. The branch points themselves are evaluated on the original model. Distinct nonproportional forms cannot vanish together at arbitrarily large depth, by their nonzero determinant. This proves coverage at all denominators, including near clusters at a bad reduction prime.

| Target | Paths after original cover | Residual paths | Split prime, root of $T^2-d$ | Allowed local ratio tuples | Residual matches |
|---|---:|---:|---|---:|---:|
| $(13,-3,-1)$ | 129 | 6 | 61, 27 | 13 | 0 |
| $(13,-1,-1)$ | 189 | 6 | 73, 27 | 15 | 0 |
| $(13,13,-13)$ | 123 | 12 | 61, 14 | 13 | 0 |
| $(13,3,-3)$ | 99 | 12 | 157, 72 | 7 | 0 |
| $(15,13,-13)$ | 15 | 6 | 211, 60 | 7 | 0 |
| $(18,7,2)$ | 36 | 6 | 53, 22 | 10 | 0 |

A second implementation enumerates the split projective line modulo $q^{1+\max v_q(\det(\ell_i,\ell_j))}$, where at most one form is undetermined, and reproduces every displayed local image. The last target has a second certificate using the full residue field at inert 17. Its 1,158 visited cells give ten ratio tuples and again no residual match. Certified class groups, the preceding covering argument, and PARI elliptic rank bounds enter through the original verifier. The two local implementations share the same global covers. [Place verifier](auxiliary_places.py) · [Global replay](replay_auxiliary.py) · [Squareclasses, masks and local witnesses](auxiliary_witnesses.json) · [Local proof, finite good-prime cutoff and path symmetries](AUXILIARY_PLACES.md).

## Seed 2 and the rank-zero quotient

In target $(14,13,3)$, the preceding quadratic descent rules out every nonrational abscissa. A rational abscissa can lift via rational scale 3 or 39. The missing proof was the scale-39 curve. Its six surviving rational squareclass paths form one orbit under the six branch symmetries. On one representative, the product of forms with indices 0, 1, 2, 4 gives a four-form cover of scale 915. Passing to its elliptic model, translating one root to zero and dividing the abscissa differences by $39^2$ gives

$$
E:\quad y^2=x(x-74115)(x-3404715).
$$

The two nonzero roots are $915\cdot9^2$ and $915\cdot61^2$. The same path admits a second rank-zero quotient, the twist by 33306 of this base cubic. [Twist formula, shared Fourier coefficients and rank inventory](TWIST_FAMILIES.md). The conductor is 1,218,999,600 and the root number is $+1$. With $r=\exp(-2\pi/\sqrt{N})$, modularity and the functional equation give $L(E,1)=2\sum_{n\ge1}(a_n/n)r^n$. The Hasse bound and Euler factors give $|a_n|\le d(n)\sqrt n\le2n$. For $M=100000$ the absolute tail is at most $4r^{M+1}/(1-r)<0.000340$. Using exact Fourier coefficients and outward-rounded Arb arithmetic gives **$3.5057<L(E,1)<3.5065$**. The analytic-rank-zero theorem gives algebraic rank zero. The elliptic orders 16 and 20 at the good primes 11 and 17 bound the rational torsion by four, all visible at the cubic roots and infinity. Their four-form pullbacks are branch abscissae. Symmetry carries this conclusion through the six paths. Seed 2 over $\mathbb Q(\sqrt{13})$ therefore has precisely the five finite branch points with ordinates zero and infinity. [Seed 2 proof](RATIONAL-14.md) · [Fast central-value certificate](central_value.py) · [Cover and independent integer-series check](rational14.py) · [Rank theorem, K. Rubin's MSRI lectures](https://www.math.uci.edu/~krubin/lectures/msri2.pdf).

## Rank-zero certificates on three more targets

Four rational elliptic models occurring among the four-form covers give the final four rows. For each model PARI computes the conductor, root number and exact integer Fourier coefficients. Arb evaluates the central series with the explicit geometric tail bound used above. Both twists of a four-form quotient having rank zero force a torsion pullback. A single vanishing character rank can instead constrain the Galois trace and the permitted transformation of a nonrational abscissa. The global verifier applies these implications to each path and runs the complete torsion and conjugation step again.

| Target | Curves used | Conductor | Strict enclosure for $L(E,1)$ |
|---|---:|---:|---|
| $(13,-7,-10)$ | 2 | 16,935,992,673,600 on both | $(10.60,12.22)$ and $(3.55,5.17)$ |
| $(15,5,1)$ | 1 | 17,623,637,850 | $(0.97,0.99)$ |
| $(16,2,1)$ | 1 | 359,958,159,120 | $(1.97,2.01)$ |

This closes all 96 outstanding paths on the first target even starting before the extra finite-place test. The other two targets have twelve and six outstanding paths respectively. [Proof and individual rank certificates](CENTRAL_VALUE_TARGETS.md) · [Central series and cover replay](central_value_target.py).

## Descent to the field of the certificate

Let $L/K$ be a multiquadratic extension for which all characters in the elliptic quotient nontrivial on $\operatorname{Gal}(L/K)$ have rank zero. The two elliptic quotient differentials are independent, so $J$ is isogenous to $E^2$. The subgroup fixing $K$ acts trivially on $J(L)\otimes\mathbb Q$. If $J(L)_{\rm tors}=J[2]$, then $2\sigma P\sim2P$ after embedding the curve using the rational branch point at infinity. Distinct such points would give a moving degree-two pencil, the unique hyperelliptic pencil in genus two, so they would be branch points. All six branch points are rational, and hence each $P$ descends. A change of twist can then recover nonrational ordinates on another original model. For the three quartic rows on shape 13, the normalized extra twists have scales $-6,-2$ and rank upper bound zero. The split good reductions at 23, 71 and 73 have Jacobian orders $576,7056,5776$ with gcd 16. The 16 rational two-torsion classes account for the whole allowed order.

For seed 90 over $\mathbb Q(\sqrt{-7},\sqrt5)$ the normalized complementary scales $-2$ and 14 have PARI rank upper bound zero. The split reductions at 29, 71 and 79 give orders $576,7056,7744$, again with gcd 16. This transfers the six normalized branch points to the original quartic row.

Two further results use fields outside the 13-field census. For seed 18 take $L=\mathbb Q(\sqrt{-7},\sqrt3,\sqrt5)$ and $K=\mathbb Q(\sqrt{-7})$. Each of the six additional characters $3,5,15,-21,-35,-105$ has rank upper bound zero by elementary two-descent. At the completely split good primes 11 and 421 the Jacobian orders are 144 and 150544. Their gcd is 16. At an odd degree-one unramified place the kernel of good reduction is torsion-free, by the formal logarithm, so the gcd bounds all torsion. Thus the complete 12-point list is preserved over this degree-eight field. The same proof for seed 7 and $L=\mathbb Q(\sqrt{-3},\sqrt{10})$ uses the two additional characters 10 and $-30$, and orders 1296 and 1600 at 31 and 37. Its 12 points are likewise the original inert-17 list. Both exact lists are printed by the [multiquadratic verifier](multiquadratic.py).

## Results on the former 14-row frontier

The two new Gaussian rows are the entries for $(16,-1,-1)$ in the first table. A split-place calculation at 53 reduces nine outstanding paths to three. On all three, two four-form quotients have rational rank zero and torsion $\mathbb Z/4\times\mathbb Z/2$. Norms of the path classes force the traces to be specific two-torsion points. One trace gives $v+\bar v=1$, and the other gives $v\bar v=1$. Their common roots lie in $\mathbb Q(\sqrt{-3})$. Two rational twist lists then settle every fibre in $\mathbb Q(i)$. A separate elimination using all rational torsion and three quartets reaches the same exclusion. [Proof and point list](GAUSSIAN-16.md) · [Full cover replay](gaussian16_trace.py) · [Independent elimination](gaussian16_pencil.py).

The shape-5 real target and its shape-3 partner have empty rotation-fixed discs at both 19 and 31, including the rational axis. An elliptic trace would reduce to order three, whereas the rational Mordell–Weil image has order prime to three. The same obstruction works at inert 523 on Gaussian shape 16. A global conjugation constraint also forces every residual nonrational path on the five remaining mixed or Gaussian targets onto a single reflection. Reflections exchange the two rational rotation-fixed discs, excluding residual nonrational points there at every admissible inert prime. [Rank-one trace proof](TRACE_AT_INERT_PRIMES.md) · [General reflection certificate](REFLECTION-TRACES.md) · [Local tests and obstruction to rank-three height interpolation](FRONTIER_DISCS.md).

On the open Gaussian targets, three explicit nonrational abscissae and their symmetry orbits give 72 affine points across six rows. Seeds 8 and 82 have at least 42 points each, and seeds 10, 22, 186 and 229 have at least 30 each. The complete coordinates and the lower bounds are in a separate receipt. In the real pair, a reflected abscissa reduces to a rational parameter with denominator divisible by 8,840. The search through height one million finds no finite parameter. Both real targets still require a rational-abscissa proof as well. [Gaussian orbits and lower bounds](GAUSSIAN_REFLECTION_POINTS.md) · [Original-model coordinates](gaussian_reflection_points.json) · [Gaussian point verifier](gaussian_reflections.py) · [Real-quadratic restriction and search bound](REAL_REFLECTION.md).

A bounded search in two specified squareclass groups also certifies the same 12-point lists over 43 distinct octic fields. One octic field and one further quartic field were previously certified. The resulting 44 off-menu curve–field lists include 42 additions, all outside the 1,248 census rows. [Fields, proof and point sets](MULTIQUADRATIC_GRID.md) · [Per-field rank and reduction witnesses](multiquadratic_grid.json).

## Reproduction

Run from this directory with assertions enabled. The original-cover replay and source-list verifier use Python, cypari2/PARI, and the original cover code's SymPy dependency. The short central-value verifier also uses python-flint. The alternative rational14 verifier compiles a C++17 coefficient counter. The shape, rank-witness, fixed-disc and multiquadratic verifiers use standard-library Python and files checked into the repository.

```sh
python ../quadratic/proof17.py 7
python ../quadratic/proof17.py 18
python branch_isomorphisms.py
python rank_witness.py
python replay_recovered.py
python fixed_trace.py
python gaussian16_trace.py
python reflection_traces.py
python gaussian16_pencil.py
python frontier_discs.py
python frontier_height_obstruction.py
python gaussian_reflections.py
python gaussian11_mw_sieve.py
python real_reflection.py
python twist_families.py
python multiquadratic_grid.py
python central_value.py
python central_value_target.py
python rational14.py
python replay_auxiliary.py
python replay_auxiliary.py --frontier
python source_lists.py
python source_lists.py --export-census /tmp/crest-root-census.json
python multiquadratic.py
python rotation_discs.py ../quadratic/targets.json.gz
python alternate_chart.py ../../recovered/2026-12-07/inert17-invariant-prime113-two-closures
```

The complete export uses ascending power-basis coordinates and marks the unique point at infinity separately on each complete row.

The frontier replay tests individual unramified good squareclass covers through residue norm 1,156. The associated degree-32 cover has genus 17. Beyond that norm the Hasse–Weil bound gives a smooth residue point and Hensel lifting gives a local point. At the 1,029-list checkpoint, 33 residual nonrational paths in six targets form seven orbits under the branch symmetries and quadratic conjugation. The four Gaussian targets at that checkpoint had shapes 4, 10, 11 and 16. The two remaining nonrational problems over $\mathbb Q(\sqrt{13})$, $(3,13,-13)$ and $(5,13,1)$, are isomorphic over that field by the shape involution, so a completion would give both lists. The other four targets, of shapes 6, 8, 10 and 17 over $\mathbb Q(\sqrt{13})$, need only a rational-twist proof. Two of the six also have a rational-twist obligation. These counts concern this particular covering test. [Full stage receipt](frontier.json).

The reconciliation verifies membership and distinctness in the original quintic and field on all 1,031 complete rows. The three former residual paths at Gaussian shape 16 are now excluded globally. On the five other normalized targets the earlier covering sieve left 30 nonrational paths. A synchronized Mordell–Weil sieve at 13, 17, 19 and 41 excludes six more at Gaussian shape 11. Of the resulting 24 paths, all 18 Gaussian paths have exhibited points. The other six occur on the two isomorphic real targets. The four rational-only targets and the two mixed real targets still require six rational-twist completions. Their 36 rational paths each contain a known nonbranch point. All 74 distinct four-form quotient models arising on those paths have positive rank. The current open rows are listed in the census export.
