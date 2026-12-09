# Infinite prime-twist six-point families from exact S3 two-descent

**Date:** 9 December 2026. **Status:** Computer-assisted finite 2-Selmer certificates plus an unconditional congruence theorem. Independent source replay included. This note is a mathematical research supplement, not a claim of novelty/priority over the general theory of quadratic twists or rational-torsion classification.

## 1. The source family and exact scope

For an integer `q` with `4 <= q <= 41`, take the smallest positive integer `m` such that

    r1 = m q,
    r2 = m (q+3)/(q-1),
    r3 = m (q-3)/(q+1)

are all integers. The six roots `+/-r1,+/-r2,+/-r3` are distinct and nonzero. Set

    F_q(z) = (z^2-r1^2)(z^2-r2^2)(z^2-r3^2),
    C(q,A): y^2 = A F_q(z),
    E(q,A): Y^2 = (X-A r1^2)(X-A r2^2)(X-A r3^2).

The map `(z,y) -> (A*z^2,A*y)` is a degree-two morphism from the genus-two curve to the elliptic curve, over Q. All rational points of `C` have `X/A=z^2`, a rational square.

The completed finite census is precisely `q=4,...,41` and **signed squarefree** `A` with `2 <= |A| <= 80`, comprising 38 x 98 = **3,724 labeled smooth genus-two curves**. Their complete rational 2-Selmer upper-bound dimensions are:

| dim Sel2 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|
| curve inputs | 1,061 | 1,691 | 807 | 156 | 9 |

Every case of Selmer dimension 2 has elliptic rank exactly zero and is proved to have precisely the six branch points. The 1,061 results include the previous 60 q=13,23 rank-zero classifications and add **1,001 previously unreported labeled completions**. The other 2,663 source rows are **not** called complete; 1,691 of them have elliptic rank *at most* one.

The full census certificate is `s3_census.json.gz` (3,724 full local-image records), built with standard-library Python and separately checked by an independently implemented 2-adic, odd-adic, real, GF(2)-matrix and rational-torsion verifier. The 19 cases with finite-reduction torsion-order gcd 12 are treated separately. **Eleven actually have a rational 3-torsion point; eight have no rational 3-torsion.** In all 19, the four extra possible elliptic abscissae `X/A` fail the rational-square test; therefore all 1,061 rank-zero genus-two curves have only the six branch points. A finite-field group-order gcd of 12 is *not* by itself proof of rational 3-torsion.

## 2. Congruence theorem: 76 infinite families, not just 1,061 points lists

For each `q` let

    D_q = prod_{i<j} (r_i^2-r_j^2),
    S_q = {2} union {odd primes dividing D_q},
    M_q = 8 * prod_{ell in S_q, ell odd} ell.

The table in `prime_progressions_dense.json` gives, for **every** `q=4,...,41` and each sign `epsilon in {+1,-1}`, a *positive odd prime* `p0(q,epsilon)` coprime to `M_q`, for which the complete rational 2-Selmer calculation on `E(q,epsilon p0)` has dimension two. All 76 residues are certified independently. The only seed outside the initial `|A|<=80` census is `q=39, epsilon=+1, p0=167`, also replayed using its full local images.

**Theorem (76 unconditional prime progressions).** For any fixed row `(q,epsilon,p0,M_q)` in the certificate and **every prime**

    p congruent to p0 modulo M_q,

one has

    C(q,epsilon p)(Q) = {(+/-r1,0),(+/-r2,0),(+/-r3,0)}.

There are infinitely many such primes, of relative density `1/phi(M_q)` among all primes, by Dirichlet's theorem, since `gcd(p0,M_q)=1`. The theorem is about infinitely many rationally nonisomorphic twists within each family as well (a proof of infinitude of isomorphism classes is given in section 5).

**Proof of Selmer congruence invariance.** The elliptic curve `E(q,epsilon p)` has full rational 2-torsion. Its rational 2-Selmer group embeds, via the standard full split-cubic Kummer map, into two copies of the signed-squareclass space supported on `S_q union {p}`. At each fixed bad prime `ell in S_q`, the condition `p=p0 mod M_q` makes `p/p0` a square in `Q_ell`: at odd ell, the unit has square residue, while at 2 the odd unit is 1 mod 8. The two local elliptic curves are locally isomorphic via the square scaling `(X,Y) -> (uX,u^(3/2)Y)` with `u=p/p0`; this preserves their Kummer squareclasses and transports their **entire** local Kummer image. Each fixed generator `-1` or `ell in S_q` has the same local squareclass at the two twists, and the formal prime generator `p` has the same local image as `p0`.

At the *new* twisting prime `p`, which is odd and does not divide `D_q`, the three elliptic roots `e_i=epsilon p r_i^2` satisfy `v_p(e_i-e_j)=1`. The two independent 2-torsion Kummer vectors have valuation-parity components `(0,1)` and `(1,0)`, hence span the **entire** local Kummer image `E(Q_p)/2E(Q_p)` of dimension two. This is independent of sampling. The Legendre symbols of every fixed rational generator `-1,2,ell in S_q`, and of every fixed difference `r_i^2-r_j^2`, are determined by `p mod M_q` using quadratic reciprocity; the new prime generator is a uniformizer of valuation one. Thus the local constraint matrix at `p` is identical to that at `p0` after labeling their respective prime generators as `P`. The real image depends only on the common sign `epsilon`.

At odd primes outside `S_q union {p}`, the elliptic curve has good reduction and Kummer classes are unramified. Signed global squareclasses supported on the given set automatically satisfy the unramified valuation condition; the unramified Kummer image is the entire unramified squareclass subgroup there. Therefore there are no omitted finite local conditions. The combined GF(2) constraint matrices are identical after the canonical generator relabeling; since the certified seed rank is exactly two, every prime twist in the congruence class has

    dim_F2 Sel_2(E(q,epsilon p)/Q) = 2.

Because the rational 2-torsion also has dimension two, the Mordell-Weil rank is **zero**, unconditionally. The verifier replays all 76 seed constraints, 76 *different* primes in those congruence classes, and each component of the canonical local constraint rowspace. These 76 comparisons test implementation; the general argument above, not finitely sampled primes, is the proof of periodicity.

**Proof of rational torsion control.** For all these primes `p`, `v_p(e_i-e_j)=1`. The image of any nontrivial rational elliptic 2-torsion point is nonzero in `E(Q_p)/2`, so no nontrivial rational 2-torsion point is twice another rational point: **there is no rational 4-torsion**. For each of the 38 fixed `q`, the rational 3-division polynomial factors into the known linear factor at `X=-3 epsilon p m^2` times an irreducible rational cubic. Irreducibility is certified by a separate displayed prime (13, 19, 31, 37, 43 or 61, depending on `q`) at which the cubic has no root. Scaling `X -> epsilon p X` transports this certificate to every twist. The unique possible rational nonzero 3-torsion abscissa is therefore `X=-3 epsilon p m^2`.

If `epsilon=+1`, all elliptic roots are positive and this potential abscissa is negative, so its cubic right-hand side is negative; it cannot yield a rational point. If `epsilon=-1`, the right-hand side is, up to a rational square, `p(q^2+3)`. An odd prime `p` giving a square would divide `q^2+3`. But

    prod_{i<j} (r_i^2-r_j^2)
      = -16 m^6 q(q-3)(q+3)(q^2+3)^3/(q^2-1)^3,

so every odd prime dividing `q^2+3` also divides `D_q` (the gcd of `q^2+3` and `q^2-1` divides 4). Our progressions have `p coprime to D_q`. Thus **no rational 3-torsion** occurs for either twist sign.

Now use the classical Mazur classification of rational elliptic torsion: when all four 2-torsion points are rational, the torsion subgroup is `Z/2 x Z/2n`, with `1 <= n <= 4`. Having neither order 3 nor order 4 implies `n=1`. Hence

    E(q,epsilon p)(Q) = {O,(epsilon p r1^2,0),
                            (epsilon p r2^2,0),(epsilon p r3^2,0)}.

The degree-two genus-two map requires `X=epsilon p z^2`, so the only finite rational lifts are `z=+/-ri`, ordinate zero. Since `epsilon p` is a nonsquare, the genus-two points at infinity are not rational. Since `-epsilon p` is a nonsquare, `z=0` has no rational ordinate. This proves the complete six-point set. **Dirichlet** supplies infinitely many primes in every coprime residue class. QED.

The use of Mazur, rational 2-descent, local Kummer cardinalities, quadratic reciprocity and Dirichlet are declared external mathematical theorems. The curve-specific finite local calculations and algebraic identities are independently reproducible. No Lean formalization or new proof of Mazur is claimed.

## 3. A sharp 840-residue atlas for two paired shapes

For `q=5` the minimal branch triple is `(15,6,1)`; for `q=9` it is `(90,15,6)`. In both cases `S_q={2,3,5,7}` and **`M_q=840`, with `phi(840)=192`**. Rather than choosing a single seed class, `joint_840_atlas.py` evaluates **every** prime residue class relatively prime to 840 and checks *two distinct primes in each class*. It also proves computationally that the Selmer outcomes depend only on the four local characters

    (p mod 8, (p/3), (p/5), (p/7)).

There are exactly **32** possible character signatures, each represented by **six** reduced residue classes. The exact outcomes for the four labeled curves `(q5,+p), (q5,-p), (q9,+p), (q9,-p)` are:

| Number of six-point curve equations | Reduced residue classes mod 840 | Character signatures | Relative prime density |
|---:|---:|---:|---:|
| 0 | 102 | 17 | 53.125% |
| 2 | 72 | 12 | 37.5% |
| 4 | 18 | 3 | 9.375% |

There are no one- or three-completion cases. The individual six-point densities per labeled model are **60/192** and **48/192** for the two signs of `q=5`, and the reverse **48/192** and **60/192** for `q=9`. Every row of the 192-residue atlas, its pair of prime witnesses, and the compact 32-signature table are preserved in `joint_840_atlas.json`.

The 18 classes certifying all four models at once are

    71, 103, 127, 191, 223, 239, 247, 359, 367,
    431, 463, 487, 583, 599, 607, 703, 727, 823   (mod 840).

The `q=5` and `q=9` genus-two models have a rational inversion isomorphism that exchanges twist signs; thus the four labeled completions represent **two** underlying Q-isomorphism classes for each prime, not four. The count above is intentionally in labeled curve equations.

## 4. A simultaneous 29-equation prime progression

A separate frozen exact search over the 94 primes `3<=p<=500` found that **p0=223** has rank-zero elliptic quotients for **29** signed `(q,epsilon)` inputs. For these 29 rows take

    L = lcm_{(q,epsilon)} M_q
      = 3110089468193997860914020359457643716641275643160.

Every prime `p congruent 223 mod L` has all **29** corresponding genus-two curves with exactly six rational Weierstrass points, by the same local invariance and torsion theorem. `gcd(223,L)=1`, so the simultaneous progression contains infinitely many primes. The 29 labels contain five pairs related by the known inversion, giving **24 nonredundant labels after those five explicit identifications**; no pairwise-isomorphism classification of all 24 is asserted. The bounded search for the best seed is not presented as globally optimal; the *existence and coverage of this displayed progression* are exact and independently auditable from `simultaneous_prime_ladders.json`.

## 5. Exact rational Fricke involution and de-duplication

For any nondegenerate rational `q`, define

    q_star = 3*(q+1)/(q-3).

This is a nontrivial involution on rational parameters, with no rational fixed point. Let `m,m_star` be any nonzero rational scales of the two branch triples, and put `c=3*m*m_star`. Their six branch points are paired by inversion `r_i(q)*r_{4-i}(q_star)=c`. Consequently the map

    z_star = c/z,
    y_star = c^3/(r1*r2*r3) * y/z^3

is a rational isomorphism `C(q,m,A) -> C(q_star,m_star,-A)` on the smooth projective curves. The modular parameters satisfy the **Fricke relation**

    t(q)= (q*(q^2-9)/(q^2-1))^2,     t(q)*t(q_star)=729.

This is verified symbolically over Q(q,m,m_star), not just by samples. The integer pairs occurring twice in the 38-shape grid are precisely `(4,15)`, `(5,9)`, and `(6,7)`. Each pair identifies its 98 signed-squarefree twists under opposite sign, accounting for 294 duplicated labels among 3,724 input equations, and 104 duplicated completed labels among the 1,061 rank-zero cases. Thus **957 completed labels remain after precisely these known involution identifications**, without asserting that all 957 are pairwise nonisomorphic under every possible additional map.

To see that each of the 76 progressions contains infinitely many **nonisomorphic** curves within its fixed branch configuration, note that any Q-isomorphism between hyperelliptic twists must descend to an automorphism in `PGL_2(Q)` of the fixed set of six branch points. This stabilizer is finite (its action on three distinct points is faithful). Each such projective automorphism carries only one fixed scalar twist-squareclass multiplier. Therefore a fixed isomorphism class can contain at most finitely many distinct rational prime squareclasses `[p]`. As the progression contains infinitely many distinct prime squareclasses, it contains infinitely many distinct Q-isomorphism classes. This does not classify cross-configuration coincidences.

## 6. Trust chain and replay

No result above is inferred from a raw numerical-rank report, a few local point searches, or a congruence sampled only to a finite height. The finite engine derives the complete local Kummer images, supported global squareclasses, linear constraints and rank-zero torsion certificates; the independent verifier checks all 3,724 records with a different GF(2) elimination and local squareclass routine. The prime-progression verifier checks each of the 76 source-seed 2-Selmer certificates, its modulus, its 3-division cubic irreducibility witness, and the *entire* local constraint rowspace at a second prime in the same congruence class, without factoring the latter's much larger twisted discriminant. This is a validation of the finite input to the written uniform theorem. The exact q-to-q_star identity is checked by SymPy symbolic rational functions.

Commands from the package directory, Python 3.11+ for the main proof path:

```sh
python scan_s3.py s3_census.json
python verify_s3.py s3_census.json
python prime_progressions_dense.py
python verify_dense_progressions.py prime_progressions_dense.json
python fast_periodic_rank.py
python joint_840_atlas.py
python verify_fricke_involution.py   # optional sympy
python find_simultaneous_fast.py     # bounded optimization; not a theorem prerequisite
```

The full binary compressed receipt `s3_census.json.gz`, its SHA-256, the 76 progression records, the 840 atlas, and the fast-search independent source are in the replay ZIP. The original published 63-point-list milestone remains an independent historical result; this extension neither silently replaces its source data nor closes the other number-field census. The earlier 21/24 rational-twist panel is not counted as an additional 21 input curves in the 3,724-grid totals.