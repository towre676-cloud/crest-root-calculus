# How the point was found

The mask-2 cover was first written as an integral primitive quartic using the archived rational point on its ternary conic and a unimodular completion over the ring of integers of F. Its discriminant norm is 2¹²⁰·19⁶·151⁶.

For each of the five complex embeddings, the four quartic roots determine a positive binary Hermitian form. The search used the root weights 1/|f′(root)|, normalized to determinant one. The sum of those five forms on O_F² is a positive quadratic form in twenty integer coordinates. An integral LLL reduction of this form made the resulting Gram diagonal entries approximately 5–7. Thus a short vector in the reduced lattice corresponds to a numerator–denominator pair adapted to the covering equation.

A native recursive enumerator visited the ellipsoid of squared norm at most 49. It retained one sign for each pair and tested the quartic square condition at 45 degree-one finite places. Out of 125116830 vectors it kept six. Exact square-root extraction in F verified all six. They represent the same projective point, with different integral pairs related by units.

The subsequent exact calculation checked the original ternary conic and norm identities, reconstructed the old integral Weierstrass model, and proved the point has Kummer mask 2. This gives a point independent of the known mask-1 point. A separately minimized mask-4 cover yielded the third point. Their independence, point equations and full subgroup index now have small exact certificates.

The floating-point covariant and LLL calculations guided discovery. Every mathematical assertion in the rank-three and full-basis certificates is recomputed over exact number fields, finite fields or rational intervals.
