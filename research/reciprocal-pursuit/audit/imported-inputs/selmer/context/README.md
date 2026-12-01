# The Gaussian quintic over the Gaussian rationals

For the smooth projective curve y² = x⁵ − x + 1, three of the four surviving Gaussian Kummer orbits are complete. The remaining orbit W contributes four known points. Every point from the division hull of its known elliptic generator has now been accounted for. If its auxiliary rank is one, the fifteen known points are the entire list. The unconditional rank bound is 1 through 3. The full level-two Cassels–Tate pairing vanishes, in two explicit presentations. All three 2-Selmer dimensions lift to the 4-Selmer group.

## Reading the papers

Gaussian-Quintic-Three-Classes.pdf contains all 25 pages: the new proof on pages 1–9, the eight-page overnight handoff on pages 10–17, and the earlier eight-page Gaussian-quintic paper on pages 18–25. Bookmarks lead to each. The GRH caveat on the rational point list and the open v1 status in the original papers are superseded by the new proof. Research.md is the editable source of the new nine pages. Both original computational archives are reproduced byte for byte under inputs/.

## Running the checks

Use Python 3.10 or later with PARI/GP, cypari2, numpy, sympy and python-flint. The reference computations used Python 3.12 and PARI 2.17.2. Run with assertions enabled. Normal runs modify only the working directory. The full stages request PARI stacks of up to four GB. From this folder run:

    python replay.py quick
    python replay.py line
    python replay.py fields
    python replay.py pair-check
    python replay.py pair
    python replay.py v1
    python replay.py controls

The quick check validates the new point independently, the stored residue accounting and membership of all fifteen points. The line stage rebuilds the 229 argument from the quartic, finite groups and local parameters. The fields stage regenerates both degree-30 class certificates and reruns both Selmer bounds. The pair stage exports the full three-dimensional Selmer basis, identifies the known point with three independent characters above 31, and derives intersections of quadrics over F for the two basis classes and their sum. It verifies the supplied conic points and all three binary quartics, constructs Fisher’s Brauer representative, finds local points, evaluates the pairing in two presentations and checks both results. The faster pair-check stage verifies the saved local witnesses, covers every required place, confirms the Selmer labels and recomputes the odd Hilbert symbols by a second formula. The entries of receipts/w-two-quadrics.json are exact polynomials in the primitive element of F. The v1 stage rebuilds the rank, saturation, finite group model and both 1973 lifting steps from the six generators. The controls stage reruns the earlier negative-twist proof and both Gaussian models 1 and v2 from their archived saturated bases. The command 'python replay.py all' runs these stages in sequence. The optional --work argument selects a separate working directory. Individual class order can depend on the Python or PARI version; the tests compare invariant counts and outcomes. The original rational 70,657-class calculation is inherited from the overnight archive. Its longer em78 replay and proof are included there.

To regenerate the compact conic point for mask 4, run w_reduce_conic.py in the working em79 directory after the pair stage. It balances prime valuations and archimedean logarithms using relative norm-one elements, then verifies the norm and conic equations exactly.

The discovery of the new point used Denis Simon's open number-field descent. Its two coordinates are under receipts/v1-new.json. Replay needs only the coordinates; it verifies the equation and exact independence without Simon's discovery software. The finite W searches are supplementary. From the extracted em79 directory 'python /path/to/w_search.py 3 output.json --quartic --den 1' checks the first numerator box, and --den 2 checks the second. Both contain the positive control. Neither supplies the rank upper bound or the argument at 229. A separate bounded search on each of the three binary quartics tested 9,765,625 abscissa numerators in the absolute power basis, for each of denominators 1 and 2. No candidate passed the finite-field filters. For those exact models run w_binary_search.py with mask 2, 4 or 6 in a directory containing the primary w-common-quartics.json and wdesc.json.

The file SHA256SUMS covers the papers, original archives, programs and receipts. To verify all packaged files under Linux or Git Bash, run 'sha256sum -c SHA256SUMS'.
