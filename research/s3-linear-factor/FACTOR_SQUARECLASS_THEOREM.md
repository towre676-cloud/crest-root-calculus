# A linear-factor squareclass sieve for rational points on split genus-two curves

**Crest-Root Calculus — 10 December 2026.** Original scope: the rational S3 family from the exact q-parametrization and its 2-/3-isogenies; applied here to eight integer parameters and 350 previously open labeled signed-squarefree twists. This is a fully specified, computer-assisted finite proof **conditional on the separately proved source Selmer rank and effective-height certificates**, both bundled with the replay. No claim of novelty over the historical literature on 2-cover descent, S-unit equations, lattice point enumeration, or hyperelliptic rational points is made.

## 1. The general factorized stopping theorem

Let m,r1,r2,r3 be positive integers satisfying

    r1 > r2 > m > r3 > 0

and let A be a signed nonzero squarefree integer. Consider the smooth projective genus-two curve

    C_A : y² = A * product_{i=1}^3 (z² - r_i²),

with distinct roots. Suppose a separate, rigorous arithmetic theorem proves:

> Every rational nonbranch point of C_A can be moved by rational automorphisms to a point z=m*a/b with coprime integers `0<a<=b<=B`.

The published S3 rank-one stopping theorem supplies such a B when the associated elliptic quotient has certified Mordell-Weil rank <=1. For the eight applications below, B is the exact integer height bound in the source certificate; no new height estimate is inferred from the finite enumeration.

Set `g_i=gcd(m,r_i)`, `alpha_i=m/g_i`, `beta_i=r_i/g_i`. Then

    y² = A * (g_1*g_2*g_3)²/b^6
           * product_{i=1}^3 (alpha_i*a-beta_i*b)(alpha_i*a+beta_i*b).

For each of the six primitive linear forms `L_j=u_j*a+v_j*b`, let S0 contain **every prime dividing a nonzero pairwise determinant** `u_i*v_j-u_j*v_i`. Put `S=S0 union supp(A)`.

**Lemma 1 (supported-squarefree linear factors).** For any nonbranch rational point with coprime a,b, each nonzero `L_j(a,b)` has the form

    L_j(a,b) = sign_j * delta_j * square_j²,

where `delta_j` is a positive squarefree product of primes in S.

*Proof.* For a prime p not in S, p does not divide A or any pairwise determinant. Were p to divide two different L_j(a,b), their determinant would be divisible by p because gcd(a,b)=1, contradiction. Hence at most one form is divisible by p. The square equation makes the total p-valuation even, so the valuation of that sole form is even. This holds for every p outside S. Thus all odd p-valuations of each form are supported in S, and the displayed decomposition follows by unique factorization. □

**Lemma 2 (complete two-factor parametrization).** Pick an index i with `beta_i>alpha_i>0`, so `L_i^- = alpha_i*a-beta_i*b<0` on `0<a<=b`. Put

    x = beta_i*b-alpha_i*a >0,
    v = beta_i*b+alpha_i*a >0.

By Lemma 1, x and v belong to the finite square-supported sets

    D_S(X) = {d*s² : d squarefree product of primes in S,
                       s>=1, d*s²<=X},
    x in D_S(beta_i*B),
    v in D_S((alpha_i+beta_i)*B).

Conversely, every candidate (a,b) with these two necessary squareclass restrictions is produced by selecting x and v satisfying

    a=(v-x)/(2*alpha_i),       b=(v+x)/(2*beta_i),
    v-x ≡ 0 (mod 2*alpha_i),  v+x ≡ 0 (mod 2*beta_i),
    x < v <= min((alpha_i+beta_i)*x/(beta_i-alpha_i),
                 2*beta_i*B-x).

Since gcd(alpha_i,beta_i)=1, the two congruences determine a unique permitted v-residue modulo `2*alpha_i*beta_i` for every x. This is the **exact** derivation behind the program's residue buckets; it neither assumes an unknown squareclass enumeration nor omits high-denominator rational points. Additional gcd, sign, p-adic, and exact-square checks are only necessary filters until the last check. □

**Theorem 3 (conditional effective rational-point enumeration).** Given the external stopping bound B, the preceding two-factor enumeration, complete finite-field Legendre tests and an exact integer-square test enumerate *every rational nonbranch point* of C_A. Rational branch points `(±r_i,0)` must be added separately, as must rational points at `z=0` and infinity when A is a square or `-A` is a square. For signed squarefree `|A|>=2`, neither exceptional chart has a rational point. No claim about curves lacking the external B is implied.

The enumerator's candidate generation has a useful explicit bound. For fixed prime support S, let

    C_S = product_{p in S} (1+p^(-1/2)).

Then

    #D_S(T) <= sqrt(T)*C_S.

Consequently, for fixed coefficients, the naive pair join costs O(B*C_S²), not O(B²), with O(sqrt(B)*C_S) storage. The CRT buckets reduce the actual constant. The dependence on the number and size of bad primes is real: the bound is **not** uniformly linear in q or A as those inputs grow. In the implementation, larger-than-64-bit linear bounds require an arbitrary-precision enumerator; the attached C++ program covers the exact tested numerical ranges.

**Theorem 4 (dual-factor exclusion certificate).** Suppose two different indices i and j satisfy `beta>alpha`, and let `W_i`, `W_j` be the complete primitive candidate sets surviving all selected necessary modular tests for their factor-pair parametrizations. Every nonbranch rational point must belong to `W_i intersection W_j`. If this intersection is empty, the complete rational-point list consists of the rational branch points, with the exceptional charts handled as in Theorem 3. *No final perfect-square calculation is required for this last implication.*

## 2. Eight completed configurations

The source finite census consists of 3,724 **labeled equations** for integer q=4,...,41 and signed squarefree `2<=|A|<=80`. Its predecessor releases proved 1,359 exact six-point lists. For each q in the table below, the source's complete 2-Selmer certificate has dimension exactly three for the specified signed twists, implying elliptic rational rank <=1. When the row uses the rational Fricke chart, its twist coefficient is `-A` and the equality of point lists transports back to the original integer-q model by the proved rational isomorphism.

| Integer q | Search chart q' | Integral roots in search chart | Stopping B | Additional complete original q-twist lists | Surviving candidate counts, two factor choices | Intersection |
|---:|---|---|---:|---:|---|---:|
| 8 | 8 | (504,99,35), m=63 | 14,465,988 | 54 | 47, 73 | 0 |
| 11 | 11 | (165,21,10), m=15 | 2,085,296 | 42 | 7, 9 | 0 |
| 12 | 13/3 | (260,132,15), m=60 | 2,142,423 | 47 | 4, 10 | 0 |
| 13 | 13 | (273,28,15), m=21 | 4,707,635 | 35 | 7, 26 | 0 |
| 17 | 17 | (612,45,28), m=36 | 5,544,669 | 38 | 5, 28 | 0 |
| 18 | 19/5 | (798,510,35), m=210 | 23,353,093 | 43 | 54, 70 | 0 |
| 21 | 11/3 | (154,105,6), m=42 | 1,569,447 | 53 | 4, 8 | 0 |
| 27 | 7/2 | (315,234,10), m=90 | 5,483,788 | 38 | 15, 13 | 0 |
| **Total** | | | | **350** | | **0 for every row** |

Every line in the independent receipt binds the exact (q, chart, A), branch integer normalization, external height B, selected pair, CRT support primes, full signed-twist list, candidate (A,a,b), and 24 necessary good-prime Legendre tests. The final candidates of the two independently chosen factor pairs are disjoint in each row. The Python verifier also recomputes `N/A`, checks exact integer square roots, and independently checks that each surviving linear factor really has squarefree kernel supported by the determinant primes and supp(A).

Thus every curve in those 350 rows has exactly its six rational Weierstrass points. Under the inherited source theorem and certificates, this is an **all-height, computer-assisted** rational-point result, not a search to an arbitrary experimental bound.

### Source census after this pass

- 1,359 predecessor complete labeled lists + 350 new = **1,709 complete lists / 3,724 labeled equations**.
- Of the 1,691 original Selmer-dimension-three cases, 190 were closed in the predecessor q=4,5,6,7,9 sweep and 350 more in this pass. **1,043 Selmer-dimension-three cases remain open**.
- **972 cases** have Selmer dimension at least four and remain open. Some may have rank <=1, but Selmer dimension alone does not prove that.
- Counts are equations, not pairwise nonisomorphic curves; Fricke-identified rows retain their labels deliberately.

## 3. A built-in nonbranch positive control

For every nondegenerate rational q and rational m, the six branch roots satisfy the exact identity

    product_i (m²-r_i²) = 64*m^6.

Indeed the three normalized factors multiply as

    (1-q²) * [1-((q+3)/(q-1))²] *
              [1-((q-3)/(q+1))²] = 64.

Therefore the untwisted `A=1` curve **always** contains the nonbranch rational points `(z,y)=(m,±8*m³)`. The independent sieve actually finds this point at q=4 and q=21 when the otherwise excluded squareclass A=1 is supplied. Likewise, the A=-1 twist has a nonbranch point at z=0, which is handled separately by Theorem 3. These positive controls distinguish the soundness of the implementation from a vacuous always-empty output.

## 4. Reproduction and proof dependencies

The full ZIP contains:

- `squareclass_factor_sieve.cpp`: the primary factor-pair generator, source of the 28 complete logs;
- `verify_dual_factor_receipts.py`: a separate, standard-library-only exact verifier of the 28 emitted receipts and their pairwise intersections;
- `prepare_next_shapes.py`: regenerate all eight signed q-twist lists and rational Fricke normalizations from source data;
- `CrestRoot-S3/s3-density-height/s3_census.json`, its source scripts, and `CrestRoot-S3/s3-belyi/fricke_height_4_100.csv`, plus the original fraction-free bound machinery;
- `dual_factor_350_receipt.json`, each C++ log, a checksum manifest, and a positive-control run for A=1;
- a memory-compressed but slower *alternative periodic bitset* prototype, included as a useful engineering comparator, not as part of the new theorem.

Quick replay from the extracted archive:

    python verify_packet.py
    python prepare_next_shapes.py
    python verify_dual_factor_receipts.py

Full C++ replay (C++17 and Boost multiprecision required):

    g++ -std=c++17 -O3 -Wall -Wextra -Werror squareclass_factor_sieve.cpp -o sieve
    ./sieve 1569447 q21_fricke_rankone.txt 42 154 105 6 0 53 0
    ./sieve 1569447 q21_fricke_rankone.txt 42 154 105 6 0 53 1

The output for these two commands has four and eight primitive modular survivors, respectively; their intersection is empty. The other exact commands, including the eight q=8 and eight q=18 sharded receipts, appear in `REPLAY_COMMANDS.sh`. `verify_packet.py` checks every shipped file hash, not the mathematical truth of the source claims; `verify_dual_factor_receipts.py` independently checks the mathematical contents of the stored receipts. Regeneration of the inherited Selmer and Fricke height certificates remains governed by their own prior CI-green scripts and is included in the package.

**Proof boundary:** the 2-Selmer upper bound and height inequality are external inputs from previous certified research in this repository. We do not claim a generic effective Mordell algorithm outside this rank-constrained S3 family, prove numerical elliptic rank values beyond the upper bounds, formally verify in Lean, or assert historical mathematical priority.
