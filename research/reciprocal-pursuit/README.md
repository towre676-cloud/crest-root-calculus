# Crest–Root: uniform heights, exact moduli certificates, and recovered families

This is the text-only mathematical source and replay edition. The graphical reading editions and presentation assets are published on the Site and in the complete ZIP:

- [Illustrated height chapter](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/index.html)
- [Complete mathematical proof](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/proof.html) and [typeset PDF](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/proof.pdf)
- [Recovered groups, complete families, and Prym geometry](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/recovered/index.html)
- [Full research and replay ZIP, including the reading editions](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/reciprocal-pursuit.zip)

The `web/` directory is supplied through those reading editions and the full ZIP. The pinned `upstream/illustrated.html` is retained here because it is part of the exact upstream source audit. Document build sources are included under `document/`; the complete ZIP supplies their matching presentation assets.

## Established conclusions

For C: y²=x⁶−1, the reciprocal images on E: v²=u³−1 have the following absolute logarithmic abscissa-height bounds:

- **One real height direction:** h(x) ≤ 1.53606849323388… < 1537/1000. No generator or field-degree-dependent Northcott ceiling is needed.
- **One complex multiplication plane:** h(x) ≤ 1.71033668245851… < 1711/1000. The auxiliary rank over Q(ζ24) is exactly two, so this gives a concrete unconditional application of the extension.
- **Higher rank:** supplied independent maps, a positive degree matrix, explicit error bounds, and a rank gap give a finite Gram-matrix height certificate. `research/height_frame.py` checks its rational matrix data exactly.

The fixed moduli chart now has an exact polynomial-identity checker. A positive example is the smooth genus-nine complete intersection

    sigma_2 = sigma_4 = 7X0+2X1+5X2+2X3+9X4 = 0.

It contains [-180:315:126:630:-140]. Five unit singular ideals in characteristic eleven certify geometric smoothness. Fan–von Känel's published theorem gives a finite plane-height bound 10^(10^12)·210^24 for its degree-twelve plane presentation over Q.

**Universal unconditional termination for arbitrary curves is not proved.** The missing statement is the existence of adequate auxiliary maps or another effective certificate for every input curve. Neither a successful fixed-chart search nor fair enumeration proves that existence statement.

## Replay

Python 3.11 or later and SymPy are sufficient for every new check run by this package:

```sh
python -m pip install -r requirements.txt
python -B run.py
```

The replay checks the pinned upstream source, exact 18-point calculation, reciprocal identities and rational numerical ceilings, all six complex multiplication maps, the height-matrix checker, the moduli example, the recovered Gaussian point/class identities and all saturation rows needed for the index bound, and both Dickson/Prym verifiers. It writes `verification.json` and `replay-output.txt`.

The full historical PARI/cypari2 reconstruction is a separate task. In particular, the prior unconditional Selmer upper bound three, the bad-place minimality/Tamagawa rows, and the earlier source partition/localization remain named mathematical dependencies. This qualification concerns what was freshly rerun, not a reintroduction of GRH. Read `audit/recovered-proof-audit.md`.

## Recovered mathematics

The later Gaussian packet supplies E(F)=ZG⊕ZP2⊕ZP4 and explicit representatives of all eight binary Selmer classes. An occupied auxiliary torsor does not give a new Q(i)-point on the original quintic; its complete projective count is fifteen. The old claim that all three displayed Selmer representatives were units is corrected in the audit.

For every m≥1, the Gaussian pullback family y²=x^(5m)−x^m+1 over Q(i) has 15 points if m=1, 13 if m=3, 12 if m is even, and 11 if m is odd and at least five. The fixed-target recognizer decides existence of a nonconstant map in its stated hyperelliptic input class. A negative result does not solve that input's rational points.

For every k≥2, the Dickson family w²=(s²−4)D_k(s) has complete point lists over Q, Q(i), Q(√2), Q(√−2), and Q(ζ8), an exact period-eight count table and sharp h(s)≤log2. The supplied ramified-cubic Prym comparison controls the isogeny cost by g log3. Absolute simplicity/non-CM endomorphism certificates are established in dimensions 3,9,27,81,243; the all-level shift-seven no-CM-factor statement is separately proved.

## Reading editions and provenance

- [Illustrated chapter](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/index.html): the interactive height construction.
- [Recovered chapter](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/recovered/index.html): the full group, complete families, and Prym geometry.
- [Complete proof](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/proof.html) and [PDF](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/proof.pdf): the new theorems, exact Bézout appendix, and scope.
- `document/`: permanent typesetting sources and build/quality receipts, with generated intermediate files omitted.
- `upstream/`: byte-identical five-file source from GitHub commit d78adb69e9fdc90cd717cf06f3d651a5d6da1dc3, plus its provenance record.
- `reconciliation/gaussian-latest/`: selected complete mathematical modules from the later packet. The obsolete top-level archive wrapper and recursively embedded predecessor ZIPs are not required by this package's replay.
- `reconciliation/descent-latest/`: the new Dickson/Prym modules, without superseded Gaussian open-status prose.
- `audit/`: independent checks and explicit imported proof inputs.

The [published chapter](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/index.html) and [full ZIP](https://crest-root-illustrated-edition.towre676.chatgpt.site/stopping/heights/reciprocal-pursuit.zip) contain the reading editions. The edition's earlier finite-coverage chapter retains the fifteen-point source census and the local 61-adic proof.

The underlying height method belongs to the Dem’janenko–Manin tradition. The moduli example applies the published Fan–von Känel family. No priority for these general methods or novelty of the specific curve is claimed.
