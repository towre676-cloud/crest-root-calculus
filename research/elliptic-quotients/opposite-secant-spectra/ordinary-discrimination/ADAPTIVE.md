# From ordinary coefficients to an exact discrimination decision

Given two positive definite integral ternary Gram matrices of the same determinant, the algorithm returns their first differing ordinary norm and the two signed representation counts, or certifies that all counts coincide. For the census, the input can instead specify a parent and its two secants. Comparison of the resulting ternary forms concerns their ordinary theta series. The separate census proofs establish equality of their elliptic quotient counts.

## Two finite stopping bounds

Write the ordinary theta series as $\theta_G(q)=\sum_{v\in\mathbb Z^3}q^{v^tGv}$. For either child, let $a\le b\le c$ be the squared successive minima. Schiemann's equal-determinant theorem implies that agreement of all representation numbers through $S(a,b,c)$ forces integral isometry, where

$$
S(a,b,c)=\left\lfloor\min\left\{
a-b+3c,\frac{11a-6b+34c}{13},-a+2b+2c,
\frac{4a+b+5c}{3},-\frac{2a}3+3b+c,
\frac{14a}9+b+c,3c\right\}\right\rfloor.
$$

The minimum of the two child bounds is valid. Successive minima are intrinsic to the form. To compute them, enumerate complete shells in increasing order, keeping the first nonzero vector, then a vector independent of it, then a vector independent of both. The first norm at which the span attains each dimension is precisely the corresponding squared minimum. The coordinate vectors give an initial upper bound for the third one. [Schiemann, *Math. Ann.* **308** (1997), 507–517](https://doi.org/10.1007/s002080050086) · [Felix Rydell, *Three Perspectives of Schiemann's Theorem*, Theorem 5.3.4, printed p. 43](https://gupea.ub.gu.se/server/api/core/bitstreams/27343d34-fb1f-4b4e-b381-70451449a542/content#page=52).

A second bound follows independently from modularity. The even matrix for the classical theta-series convention is $2G$. Its level $N_G$ is the smallest positive $N$ for which $N(2G)^{-1}$ is integral with even diagonal. If $D=\det G$, $N_G$ divides $4D$, since substituting $4D$ gives $2\operatorname{adj}G$. The two ternary theta series have weight $3/2$ at joint level $N=\mathrm{lcm}(N_{G_1},N_{G_2})$ with the same character because their determinants agree. For their difference, the half-integral-weight vanishing bound is

$$
T(N)=\left\lfloor\frac18\,[\mathrm{SL}_2(\mathbb Z):\Gamma_0(N)]\right\rfloor
=\left\lfloor\frac{N}{8}\prod_{p\mid N}(1+p^{-1})\right\rfloor .
$$

The same argument permits $N=4D$. The code computes the actual joint level from the adjugates, and works through the smaller of the shape and level bounds. A zero constant difference is automatic. The Sturm bound can be zero, in which case the equality conclusion already follows. [Walling, Corollary 2.5 in degree one](https://people.maths.bris.ac.uk/~malhw/theta3.pdf) · [Kumar and Purkait, Lemma 3.1](https://doi.org/10.1007/s00013-014-0622-8).

## A comparison using only the determinant and coefficient queries

Suppose the two input lattices are promised to be realized opposite-secant children from the census construction, with the same quotient counts in every degree. A coefficient oracle suffices for each lattice. At a candidate norm $n$ request the two ordinary counts and stop at the first mismatch.

There are only four residue classes to inspect. Over $\mathbb F_3$ the nondegenerate parent has square determinant and is equivalent to $x^2+y^2+z^2$. Its four conic points have all three coordinates nonzero. Up to signs and permutation, any two opposite secants are $x=y$ and $x=-y$. On either plane the restriction is $2x^2+z^2$. Norm one in this field forces $x=0$, so the common $z$-axis accounts for every norm-one residue on both planes. Thus vectors with norm $1\bmod 3$ contribute equally for **all** such indices. The refined forms take values $0,1\bmod 4$, and quotient equality plus divisor summation gives equal ordinary counts at all squares. Every possible differing index therefore belongs to $0,5,8,9\bmod12$ and is nonsquare. [Opposite-secant incidence proof](../README.md#the-level-three-classification).

With $B=\lfloor(D+128)/12\rfloor$ for $D\ge800$ and $B=\lfloor3D/8\rfloor$ otherwise, the determinant theorem gives a stopping bound. If $s=B\bmod12$, the total number of candidate indices is exactly

$$
4\lfloor B/12\rfloor+\#\{r\in\{5,8,9\}:r\le s\}
-\lfloor\sqrt B/3\rfloor.
$$

The last term removes squares of multiples of three, the only squares among the four residues. Hence this procedure needs at most $D/36+O(1)$ paired coefficient queries, and certifies equality if it exhausts the list. Its code entry point is `compare_from_counts(D,left_count,right_count)`. This conditional algorithm uses only the promised mathematical inputs. The Gram-based algorithm below can establish its result without the square-equality or secant hypotheses. A query that never separates the two members of an individual pair can still distinguish different pairs in a catalogue, as the norm-4 branch below demonstrates. [Determinant theorem](determinant-families.md#worst-case-ordinary-prefix-length).

## Enumeration and certificates

Each secant has two linearly independent endpoints modulo three. Their cross product gives a nonzero normal $\nu$. The child consists of the integer vectors satisfying $\nu\cdot v=0\bmod3$. Solving this congruence at a unit pivot gives an integral basis $P$ of determinant three and child Gram $P^tGP$. The determinant is checked against $9\det G$. After locating the first mismatch, the program cross-checks **every** coefficient up to and including that norm by enumerating the parent and filtering its vectors by the two congruences. An equality certificate uses the complete stopping interval.

The ellipsoid enumeration uses integer arithmetic. For diagonal entries $a,b,c$ and off-diagonal entries $u=G_{12},v=G_{13},w=G_{23}$, put $H=bc-w^2$ and $K=cu-vw$. Completion of squares gives

$$
Hc\,Q(x,y,z)=H(cz+vx+wy)^2+(Hy+Kx)^2+cDx^2.
$$

Starting with $cDx^2\le HcB$, the remaining integer radii at fixed $x$, then at fixed $(x,y)$, follow by integer square roots. Thus the enumeration accounts for both signs, all boundary points and the origin. For the general solver the prefix grows geometrically, and the last block is clipped to the stopping bound. The receipt gives the inputs, squared minima, two bounds, exact witness counts, and a SHA-256 checksum of both complete count prefixes in the specified order. Replay compares the raw integer coefficients before taking any digest. Constructing this certificate can inspect multiple coefficients. Once a pair is specified and the witness is available, a single observation of that coefficient identifies a promised member of the pair.

## Two finite catalogue questions

For the 280 pairs of child determinant at most 200,000, the first ordinary difference ranges from 5 through 269, with median 12. The shape bounds range from 42 to 575 and the joint-level modular bounds range from 432 to 69,120. Every first difference is certified in both parent and child coordinates. Holding the menu fixed at ordinary norms 1 through 600 yields two further exact catalogue results.

| With the determinant supplied | Result on the original catalogue |
|---|---|
| Choose a panel separating the designated members within every pair of that determinant | Of 145 determinants, 132 require one coefficient, 10 require two and 3 require three |
| Identify any promised catalogue child, using previous observed counts to select the next norm | Of 145 determinants, 95 have optimal worst-case depth one, 39 have depth two and 11 have depth three |

The first calculation encodes each norm by the subset of pairs it separates at that determinant. Dynamic programming over unions returns a minimum-cardinality covering panel, breaking ties lexicographically. For example, the three hardest determinants are 36,864 (norms 17, 29, 104), 92,160 (5, 17, 200) and 161,280 (17, 89, 317).

For the second calculation, a query partitions the current candidate set by its exact count. A singleton is resolved in depth zero. A larger set is resolvable in depth $h$ precisely when some permitted norm splits it into proper parts, each resolvable in depth $h-1$. Memoized exhaustive search starts at depth zero and increases the budget until it succeeds. Equivalent partitions can share a representative query. The stored decision trees were traversed using all 560 input signatures. At determinant 9,216 there are six candidates. Read the count at norm 4. A count of zero directs the second query to norm 117, whose four possible counts are 0, 2, 4 and 6. A count of two directs the second query to norm 17, whose possible counts are 0 and 2. Every branch ends at a unique child.

All 560 occurrences have distinct signatures after including their determinants, and therefore represent 560 distinct integral isometry classes. The decision-tree guarantee assumes catalogue membership and a known determinant. The catalogue tables and their optimality are fitted on the full recovered corpus. The frozen panel's independent holdout result must be read separately.

## Extension through child determinant 300,000

Comparing in both lattice presentations and replaying the restricted coefficient schedule reproduces all 133 first-witness and frozen-panel count records from the four new determinant bands. Their 75 determinants support 266 distinct catalogue children. The largest first difference, 524, occurs twice at determinant 299,520, both times with signed counts 0 and 2. The smallest is 5 and the median is 12. The pair-specific shape bounds range from 198 through 675, and the half-integral-weight bounds from 6,912 through 103,680. The restricted coefficient schedule took at most 84 paired queries in the original census and 167 in the extension.

| Catalogue objective, norms through 600 | New determinants requiring 1, 2, 3, 4 queries respectively |
|---|---|
| Smallest fixed panel covering the designated pairs at that determinant | 65, 9, 1, 0 |
| Smallest worst-case depth for identifying any catalogue child of that determinant | 50, 19, 5, 1 |

Determinant 258,048 has seven pairs and requires three norms for a fixed within-pair cover. The lexicographically first minimum panel is 5, 17, 405. Determinant 299,520 is the unique four-query case for full identification. It has 26 candidate children. Across the two disjoint determinant ranges, the decision trees identify any of 826 promised classes in at most four queries once the determinant is supplied. These trees were fitted to their respective catalogues.

## Replay

Run these commands in this directory from a checkout containing the historical certificates. Python 3.10 or later and the standard library suffice.

~~~sh
historical=../../../recovered/2026-12-07/towre676-cloud-research-audit/quotient-panel
python check_adaptive.py "$historical"
python adaptive_receipt.py neighbour-certificates.json "$historical/local-square.json" --verify adaptive-200000.json
python identify_catalog.py adaptive-200000.json --verify identification-200000.json
python adaptive_receipt.py band-225000.json band-250000.json band-275000.json band-300000.json --verify adaptive-extension.json
python identify_catalog.py adaptive-extension.json --verify identification-extension.json
~~~

For a single object with fields `parent` and `secants`, run `python adaptive.py pair.json`. Other callers can directly pass two explicit child matrices to `discriminate_grams(left, right)`. The membership pairs in the decision-tree leaves use zero-based row and side indices into the corresponding adaptive receipt.
