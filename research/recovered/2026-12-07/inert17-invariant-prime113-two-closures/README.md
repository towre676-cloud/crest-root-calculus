# Inert-17 VII: invariant norm-height campaign

Two additional normalized Mordell cases: (3,13,1), (5,13,-13), each with exactly 24 projective points. See PASS7.md for the mathematical argument and precise scope. PROOF.md, PASS3.md, and PASS6.md record the inherited height, analytic and covering machinery. The previous rank/basis receipt is included; the height driver recomputes the basis and rank assertions for both targets. Python 3.10+ standard library; assertions must be enabled.

From this directory:

    python run_invariant_campaign.py

The driver regenerates the covering and rational-height certificates, all six full-field local partitions, invariant charts, ordinary refinements, branch exclusions, and synchronized primary sieves at prime 113. It then reconstructs exact witnesses and rechecks both complete point lists. To replay in separate stages:

    python run_invariant_campaign.py 3 13 1
    python run_invariant_campaign.py 5 13 -13
    python verify_completion.py

Both segmented runs succeeded from a clean copy containing source and the basis receipt only, with no precomputed covers, contents, disc or MW receipts. Their logs are included. The additional collinearity and determinant assertions were then executed for both charts. The accumulated census total includes prior certified stages; this archive does not rerun the entire 1248-row census. No repository or public site update is claimed.

`two_completed_rows.json` contains complete exact point lists. `invariant_*.json` records the invariant roots and odd-valuation exclusions. `quadratic_mw_*.json` contains the terminal finite tables. No rank-three or general effective Mordell termination claim is made.
