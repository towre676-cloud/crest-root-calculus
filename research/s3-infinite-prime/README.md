# S3 prime twists: 3,724 exact records and 194 infinite prime families

**Research continuation, 9 December 2026.** This supplement is stacked on [the S3 elliptic quotient and 63-list proof](../residual-elliptic-pair/README.md). The exact scope is 38 integral branch configurations indexed by \(q=4,\ldots,41\), with 49 positive squarefree twists \(2\le a\le80\) and both signs \(A=\pm a\), yielding **3,724 labeled smooth genus-two equations**. It independently verifies their full rational 2-Selmer upper bounds and proves **1,061 complete six-point rational lists** (1,001 new labeled completions beyond the prior 60). It is not a certificate for all arithmetic twists or a general Mordell algorithm.

The input is
\[
C_{q,A}:\;y^2=A\prod_{j=1}^3(z^2-r_j^2),\quad
r=(mq,m(q+3)/(q-1),m(q-3)/(q+1)),
\]
where \(m>0\) is the least positive integer making the triple integral.

The source-derived Selmer dimensions are:

| \(\dim_{\mathbb F_2}\operatorname{Sel}_2 E\) | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|
| Number of input curves | **1,061** | 1,691 | 807 | 156 | 9 |

The 1,061 dimension-two cases have elliptic rank zero. All rational torsion is screened using good-prime group counts and exact 3-division, including 19 gcd-12 exceptions (11 genuine rational 3-torsion, eight spurious gcd-12 cases); in every exception, the extra elliptic abscissae fail the necessary rational-square lift to the genus-two curve. Hence every completed genus-two list has precisely its six rational Weierstrass points.

**Infinite result.** For every one of the 38 q-shapes and both twist signs, `prime_progressions_dense.json` contains a prime \(p_0\) and modulus \(M\) such that every prime \(p\equiv p_0\pmod M\) yields exactly those six points. The proof is by full local 2-Selmer transport, no-4 and no-3 rational torsion, and Dirichlet, not by testing finitely many primes. Its scope and input hypotheses are in [INFINITE_PRIME_THEOREM.md](INFINITE_PRIME_THEOREM.md). For example, at q=5 the branch triple is (15,6,1) and every prime \(p\equiv11\bmod840\) has exactly the six branch points.


**Extended infinite theorem.** The 76 q=4..41 progressions remain in the original frozen `prime_progressions_dense.json`. A separate, independently replayed extension to **q=42..100 and both signs adds 118 prime progressions, for 194 unconditional infinite prime families total**. The complete q=4..100 source is `prime_progressions_100.json`, with [proof and trust boundary](EXTENDED_PRIME_THEOREM_100.md) and an explicit 97-row [CSV](prime_progressions_100.csv). Each new seed has complete local Kummer witnesses independently checked and a *different second prime* in the same residue class with matched entire constraint rowspace; all 118 exact receipts are committed in `extended_progressions_replay.json`. The largest new seed is 137. The finite 3,724-curve/1,061-list survey retains q=4..41, and no new finite survey total for q=42..100 is asserted.

**Joint residue atlas.** For q=5 and q=9 and both signs, the 192 coprime classes mod 840 divide into 102 classes certifying none, 72 certifying two and 18 certifying all four **labeled** equations. The 18 classes have relative prime density 9.375%. q5 and q9 are related by an explicit rational involution reversing the twist sign, so "all four" means two distinct isomorphism classes under this known identification, not four. Their entire 192-entry atlas is in `joint_840_atlas.json`, the 32 compact signature rows in `joint_840_signatures.csv`.

**Simultaneous progression.** One prime class
\[
p\equiv223\pmod{3110089468193997860914020359457643716641275643160}
\]
certifies 29 labeled curves simultaneously (24 after five known inversion pair identifications); this is a bounded best-seed search through primes at most 500, not a proof of globally optimal coverage.

## Reproduction

From this directory, install Python 3.11+; the first six commands use the standard library only:

```bash
python scan_s3.py s3_census.json
python verify_s3.py s3_census.json
python prime_progressions_dense.py
python verify_dense_progressions.py prime_progressions_dense.json
python fast_periodic_rank.py
python joint_840_atlas.py
python verify_simultaneous.py
python extend_prime_progressions_100.py
python verify_extended_progressions.py 42 59
python verify_extended_progressions.py 60 79
python verify_extended_progressions.py 80 89
python verify_extended_progressions.py 90 100
python verify_fricke_involution.py
```

The last command uses SymPy. `find_simultaneous_fast.py` reproduces the 94-prime bounded optimization but is **not a theorem prerequisite**. `verify_simultaneous.py` checks the committed 29-case certificate. `fast_periodic_rank.py` independently checks 1,178 source prime twists and removes the need to factor large twisted discriminants in the 840 and simultaneous sweeps. `verify_dense_progressions.py` checks a second prime and full local constraint rowspaces in all 76 congruence families.

The full 3,724-record source receipt (`s3_census.json.gz`, not checked into this branch because it is generated from source) is included in the external replay archive. The committed source and 194/192/simultaneous certificates are sufficient to regenerate and verify it. Use `gzip.open` or `gzip -cd` for the compressed copy. No point list is inferred from a height-limited search.

**Source/boundary:** the CRT three-twist rank-one predecessor and the general isogeny family live in the parent draft PR. Theorems of local Kummer groups, global 2-descent, Mazur's torsion classification and Dirichlet are used as established results, not reproved here or formalized in Lean. Historical originality of these particular parameterizations is not asserted. No merge to the default branch or public Site update is part of this draft.
