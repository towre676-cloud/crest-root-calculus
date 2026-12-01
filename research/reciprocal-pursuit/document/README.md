# Complete proof companion

Run `python3 document/build_proofs.py` from the package root. The command writes:

- `web/proof.pdf`: the full mathematical companion, typeset with XeLaTeX and Latin Modern Math.
- `web/proof.html`: the same complete mathematical text in native MathML, using the chapter's `style.css` and no external equation-rendering service.

The document combines the complete notes `research/height_extension.md` and `research/moduli-certificates.md`, a current theorem/scope introduction, and two explicit appendices. Appendix A reproduces and proves the exact duplication and addition height constants. Appendix B records the four-twist rank calculation needed for the application over the 24th cyclotomic field.

The HTML contains the chapter's required `moduli-route` anchor, along with `reciprocal-route`, `bezout-appendix`, and `rank-appendix`. Equation numbers are displayed alongside native MathML, and all internal fragment links are checked.

The build records source and output SHA-256 hashes, transformations, renderer choices, and warnings in `build-report.json`. Original research sources are not rewritten. Typesetting changes normalize equivalent TeX syntax, render prose formulas as mathematics, add navigation anchors, and improve page breaks.

The local pipeline uses its included preamble, adapted from `mordell-machinery/document`, and makes no network requests. When available it reuses the previously installed TeX format; otherwise it builds a local format from the installed TeX distribution. All generated intermediates and Poppler review images remain in `document/build/`. The Site stylesheet and main page are not modified.

The mathematical scope remains explicit throughout: restricted effective height theorems and finite verification do not establish a universal arbitrary-curve existence or stopping theorem. No new point census over `Q(zeta_24)` is asserted.
