# Inert-17 VI — automated reflection descent

**Result:** six additional complete curve–field lists, each with 24 projective points. Cumulative mathematical count: 1,007 of 1,248 (241 open), assuming the 991 source-census closures and ten closures from passes IV–V. The program independently regenerates the four normalized 24-point results in passes IV–VI. The two other rank-certified normalized targets have certified rational-abscissa lists but remain open on three nonrational square-class paths each.

## Run

Python 3.10+ standard library; no Sage, PARI, network, or optional packages. Extract the archive, enter the directory containing `run_campaign.py`, and run with assertions enabled:

```sh
python run_campaign.py
```

The driver rebuilds the covering paths, the reflection systems, all five elliptic quotient candidates per surviving system, exact local partitions, height-isolation receipts, synchronized sieve, point transfers and summary. It uses the six rank-certified seeds in `basis_results.json`; `basis_witnesses.py` rechecks their rank witnesses and formal basis arithmetic. It automatically selects the reciprocal-transport route when applicable. `complete_points.py` explicitly checks the source theorem before accepting transport and verifies the six original source-row models. It is a computer-assisted proof with the analytic norm-height lemma in `PROOF.md` and original Inert-17 source as mathematical dependencies, not a formal Lean proof. No repository or public site was modified.

## Key outputs

- `campaign_summary.json`: six normalized targets, exact statuses and new census row counts.
- `six_completed_rows.json`: 138 verified affine point records in source power bases, plus the unique infinity per row.
- `systems.json`: all eight reflection square systems, complete local congruence screens, exact witness searches, reciprocal isomorphism and auxiliary models with rank/primitive-generator certificates.
- `mw_results.json`: formal coordinate sets at 11, all tested synchronized prime tables and decisive primes 83, 41 and 127.
- `cover_*.json`: exact upper sets and covering/trace witnesses for every path.
- `height_*.json`: conditioned local-content upper sets, exact exponent vectors, residue survivors and derivative tests for every height-isolated path.
- `replay.log`: clean staged replay. The first single invocation hit the tool execution limit at the final q=43 partition; the last height stage was rerun in that fresh directory with the symmetry-reuse optimization, followed by the terminal sieve, point verifier and report. All required stages passed. A normal unconstrained Python run can use the one-command driver.
- `PASS6.md`: new mathematics, scope, proof dependencies and exact transfer details. `PROOF.md`, `PASS3.md`, `PASS4.md`, `PASS5.md`: earlier arguments retained for reference.

The compiler supports the two real quadratic fields Q(sqrt(2)) and Q(sqrt(13)) with supplied certified rank-two formal bases. It does not promise termination or completeness for arbitrary genus-two curves or number fields. A bounded witness search is used only to locate candidate generators, never to exclude rational parameters. No result is certified merely because a search cap was reached. The source transfer table is a transcription of six open rows from the pinned original register; the complete register is linked in the proof rather than bundled.
