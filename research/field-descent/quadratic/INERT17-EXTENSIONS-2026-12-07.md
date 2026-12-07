# Inert-17 extensions — recovered campaign record, 2026-12-07

Baseline: [INERT17.md](INERT17.md) and `proof17.py` on main, with 991/1248 completed rows. The recovered Pass VII archive reports 16 further additions from passes IV–VI and two from VII, totaling 1009/1248 (239 open). This is the archive's reported cumulative certificate, not a new replay of the entire census; the canonical census is unchanged in this commit.

## Pass VII: invariant norm-height theorem

Over an unramified inert quadratic completion, in a rational nonbranch residue disc write v=r+p(X+Y sqrt(d)). The conjugation-invariant norm-height map has a restricted integral expansion even in Y, so substitution B=Y² gives a map Psi(X,B). Under the rank-two height and integral differential hypotheses, its reduction modulo p is A X+C X²+D B. The two character height coefficients are diagonal, and the local logarithms share one conjugation character; hence C and D are collinear modulo p. If det(A,D) is a unit, projection along a functional annihilating D solves uniquely for X modulo p, and then for B. Since det(A+2CX,D)=det(A,D), Hensel lifting gives a unique invariant solution for each right-hand side in the chart. Odd valuation of B excludes the entire original disc. This argument depends on the prior norm-height, local-content, and rank certificates, not simply finite sampling.

The archive reports prime 113 synchronized sieves close source seeds 33 and 60 over Q(sqrt(13)), 24 projective points each. Normalized targets (3,13,1), (5,13,-13). The source quintic coefficient lists (ascending) are [36,540,3113,8630,11501,5880] and [-400,-10800,-113139,-578502,-1449819,-1428840]. Common x-denominators 19663560 and 58990680. The archive records clean segmented replays and exact closure assertions. No rank-three or general effective Mordell termination claim.

## Original archives recovered and ZIP integrity checked

| Archive | SHA-256 |
|---|---|
| inert17-symmetry-extension.zip | 28350c87e55cd2806c8a3aa7b317dc10d9a18197f9a2468697d67084f0a496d2 |
| inert17-norm-height-extension.zip | 9f4e8f6b9b636bc4d725379ceb06a80e23e633fb1d58e8e179f4258e981910bb |
| inert17-reflection-orbit.zip | ce1fd015fcb05e9c4ec9f45e5c0127a5b231545ced20b879d24302919ab425b5 |
| inert17-prime83-five-closures.zip | e83fa817095a7ebca3df5b4c8379a09c40e3b59d54d79d21f7a597f5fdeb9a8b |
| inert17-prime41-five-closures.zip | 47f7ce79af32a0335c2f43fa74afaf2f6cb4a30507feefd9a11336591453709b |
| inert17-automated-reflection-six-closures.zip | 14b309f4b74320feb65223ed6bca7036d6d953ed06cbab40fe27101773141ea6 |
| inert17-invariant-prime113-two-closures.zip | c3ddc6fa05af8635528baff066b55e7f5471e59c0b2ea01857eba5794669068d |

Pass VII archive has 55 members including PASS7.md, run_invariant_campaign.py, invariant_chart.py, quadratic_mw.py, verify_completion.py, two_completed_rows.json and clean replay logs. Original archive files are not yet imported by this commit; ZIP CRC validation is not mathematical verification.
