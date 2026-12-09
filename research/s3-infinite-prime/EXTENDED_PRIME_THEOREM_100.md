# The 194-progression extension: q=4,...,100, both signs

**9 December 2026.** Supplement to [INFINITE_PRIME_THEOREM.md](INFINITE_PRIME_THEOREM.md), which remains the frozen proof of the original 76 progressions for q=4,...,41. This extension supplies an additional **118** fully checked prime-twist certificates for every q=42,...,100 and both signs. It does not change the finite 3,724-curve census or its 1,061 completed rational point lists, whose q range remains 4,...,41.

## Theorem

For each integer q=4,...,100, let m be the least positive integer such that

    r = (m q, m(q+3)/(q-1), m(q-3)/(q+1))

is integral. Set D_q = product_{i<j} (r_i^2-r_j^2) and M_q = 8*product_{ell|D_q, odd prime ell} ell. The file `prime_progressions_100.json` (regenerated from source by `extend_prime_progressions_100.py`) contains for **every** such q and each epsilon in {+1,-1} a prime p0 coprime to M_q. For **every** prime p = p0 mod M_q,

    { (z,y) rational on y² = epsilon*p*prod_i(z²-r_i²) }
    = { (±r_1,0),(±r_2,0),(±r_3,0) }.

There are **97×2=194 exact infinite prime progressions**. Infinitude for each follows from Dirichlet's theorem. The largest p0 newly needed for 42<=q<=100 is **137** (the earlier 76 rows include q=39 with p0=167). All 194 progressions are separately source-bound finite certificates, though distinct progressions may overlap in their prime sets or be related by a rational curve isomorphism.

## Exact uniform proof and finite inputs

The proof is *identical* to the one written for q=4,...,41 and does not require a new conjecture. For the new q, the roots remain distinct and nonzero and the two-descent support remains the primes dividing D_q, the twisting prime p, and infinity. At any fixed odd bad prime ell|D_q, the equality p=p0 mod M_q identifies p/p0 as a local square. At 2 the congruence mod 8 does the same. At p, the differences of the three rational 2-torsion abscissae have exact valuation one, so the two independent torsion Kummer vectors fill E(Q_p)/2E(Q_p). Quadratic reciprocity identifies the other local generator squareclasses. The Kummer constraint matrices at all places are therefore identical after identifying the variable representing p with the variable representing p0. This is an exact statement about complete local images, not a comparison of sampled local points.

For all 118 new rows, the source and a separate verifier prove the base 2-Selmer dimension equals two. Therefore the associated elliptic quotient has Mordell-Weil rank zero for every p in that residue class. An explicit 3-division factorization, with irreducible cubic witness at an odd prime, shows the sole possible rational 3-torsion abscissa is X=-3 epsilon p m². For epsilon positive, the cubic ordinate is negative. For epsilon negative, its rational squareclass is p(q²+3), and p must divide D_q if it divides q²+3; p is coprime to D_q. The root-difference valuations exclude 4-torsion. Mazur's theorem then makes the full rational torsion exactly E[2]. The elliptic square-lift condition X/(epsilon p)=z² produces only the six branch points; rational infinity and z=0 are excluded because ±p are nonsquares.

This supplies an unconditional rational-point theorem for all primes in the listed residue classes. It does **not** prove the full rational-point set for prime twists in other residue classes or for nonprime, nonsquarefree twists.

## Reproducibility and independence

`extend_prime_progressions_100.py` generates exactly 118 new rows and appends them, without modifying the original 76, to `prime_progressions_100.json` (194 rows total). `verify_extended_progressions.py` reconstructs **each** new base local Kummer source certificate using the separately implemented `verify_s3.verify` (which checks each witness and every local-image rank), then checks the *full constraint-rowspace at a second, distinct prime* in the same progression. The slow duplicate local witness reconstruction has been removed, but the independent re-evaluation of every source witness remains. This source-level speed optimization changes neither the mathematical local bound nor the product of local constraints.

The replay was divided into four bounded, independently completed blocks:

| q interval | New sign rows | Independently checked second-prime transports |
|---:|---:|---:|
| 42-59 | 36 | 36 |
| 60-79 | 40 | 40 |
| 80-89 | 20 | 20 |
| 90-100 | 22 | 22 |
| **Total** | **118** | **118** |

Merged checks are in `extended_progressions_replay.json`, with the individual second-prime identities, exact moduli and local rowspace check status. Use the standard-library commands from this directory:

```bash
python extend_prime_progressions_100.py
python verify_extended_progressions.py 42 59
python verify_extended_progressions.py 60 79
python verify_extended_progressions.py 80 89
python verify_extended_progressions.py 90 100
```

The extended proof of *all primes* comes from exact local transport and established theorems, not from these 118 extra finite prime checks. The original 76-prime source and 192-residue q5/q9 atlas are preserved unchanged. No pairwise Q-isomorphism classification of all 194 families is asserted; the explicit q->3(q+1)/(q-3) Fricke involution provides the only identifications counted by this research packet.

## Source control / trust

The 118-row extension is stacked on the 76-progression GitHub draft, itself stacked on the parent generic S3 Jacobian-isogeny and 63-curve completion draft. The generation and independent replay require only Python 3.11+; symbolic Fricke checks additionally require SymPy. The broader finite genus-two census over q=42,...,100 is not undertaken here. Historical novelty and priority are not claimed.