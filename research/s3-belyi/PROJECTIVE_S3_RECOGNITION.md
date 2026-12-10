# Projective recognition of hidden S3 structure in split genus-two sextics

**Exact field-of-definition algorithm — December 10, 2026**

Let \(e_1,\ldots,e_6\in\mathbb Q\) be distinct finite branch roots, and let \(A\ne0\). The input is the smooth projective genus-two curve

\[
C:\quad y^2=A\prod_{i=1}^{6}(x-e_i).
\]

Its equation need **not be even**, and the six branch roots need not visibly come in opposite pairs. The recognition task is to decide whether there is a rational Möbius coordinate \(w=(a x+b)/(c x+d)\) for which the transformed six roots are \(\pm r_1,\pm r_2,\pm r_3\) satisfying the S3 cubic identity of `S3_BELYI_RECOGNIZER_THEOREM.md`. If such a coordinate exists, return the full rational change of variables and construct the elliptic 3-isogeny certificates.

## Exact algorithm and completeness

1. List the \(15=(6-1)!!\) perfect matchings of the six branch roots. Each matching is a possible permutation into three pairs under a rational involution.
2. For each matching, determine the unique Möbius transformation \(I(x)=(A_I x+B_I)/(C_I x+D_I)\) mapping one element of each pair to its partner. This is a three-equation homogeneous rational nullspace calculation. Keep it only if it reverses all **six** roots exactly. Then \(I^2=1\) automatically, since \(I^2\) fixes three distinct points.
3. Compute the fixed points of \(I\) over \(\mathbb Q\). Its finite fixed-point equation is \(C_Ix^2+(D_I-A_I)x-B_I=0\). A rational coordinate with \(I\) conjugate to \(w\mapsto-w\) exists exactly when its two fixed points are rational; either can lie at infinity. Try both orders, giving charts \(w=(x-f_0)/(x-f_1)\), with the appropriate finite/infinite convention.
4. Every transformed branch point \(w_i\) must be finite and nonzero; confirm that their set is invariant under negation. Extract the three positive representatives of their opposite pairs, and evaluate the exact cubic \(K(r_1,r_2,r_3)\) defined in the preceding theorem. Accept if the recovered \(q,m\) reproduce all three signed branch roots **exactly**.
5. If the chart is \(w=(ax+b)/(cx+d)\), transform the curve equation by setting \(Y=y(a-cw)^3\). Then

\[
\boxed{Y^2=A'\prod_{i=1}^6(w-w_i),\qquad
A'=A\prod_{i=1}^6(ce_i+d).}
\]

This is a rational coordinate identity: \(x-e_i=(ce_i+d)(w-w_i)/(a-cw)\). The six factors yield a sixth power in the denominator, exactly canceled by \(Y^2\). Since \(\{w_i\}=\{\pm r_1,\pm r_2,\pm r_3\}\), the new sextic is \(Y^2=A'\prod_j(w^2-r_j^2)\). The accepted certificate then constructs the two elliptic quotient cubics, rational forward and dual Vélu 3-isogenies, kernel quadratic characters, and a degree-twelve square-Jacobian isogeny with rational-point image cokernel annihilated by six.

**Completeness theorem.** If the input split sextic is **PGL2(Q)-equivalent** to one of the nondegenerate even S3 models, this algorithm finds at least one valid chart. Indeed, conjugating the standard \(w\mapsto-w\) involution gives a rational involution on the original branch set that pairs its roots and has two rational fixed points. That involution occurs in the list of 15 matchings. A rational conjugating chart is unique up to \(w\mapsto cw\) or \(w\mapsto c/w\). A rational scaling preserves the homogeneous cubic recognition law; inversion produces the rational Fricke counterpart, which also satisfies it. Conversely, each accepted certificate is an explicit rational isomorphism to the standard S3 form, so false positives are excluded by construction. \(\square\)

**Trust boundary.** This is a rational, fully split *degree-six* recognizer. It does not handle a general irreducible sextic over \(\mathbb Q\) (or nonrational branch points), a quintic with branch infinity, or recognition over a number field not implemented by its coefficient arithmetic. Its negative answer means no model of the specified rational kind, not that the curve's geometric automorphism group lacks S3 over \(\overline{\mathbb Q}\).

## Worked concealed example

Start from \(q=4,m=15\), so the positive branch roots are \((60,35,3)\). Apply the rational Möbius change

\[
x=\frac{2z+1}{z+7}.
\]

The six resulting branch values are no longer \(\pm\)-paired in x. The program reconstructs a rational reflection involution, conjugates it to a sign change, returns one of the exact Fricke-related parameters \(q=4\) or \(q^*=15\), and certifies the same modular parameter unordered pair \(\{784/225,729\cdot225/784\}\). The twist coefficient is transformed exactly by the product of denominator factors; this prevents mistaken identification of models that differ by a nonsquare twist.

All rational computations use `fractions.Fraction`; the only algebra package requirement is a three-row rational nullspace in SymPy. Tests cover five actual Crest-Root model families, at least 32 randomly transformed rational examples, and a six-branch negative control.

**Reproducibility:** run `python -m unittest -v test_projective.py` and use `python recognize_projective_sextic.py A e1 e2 e3 e4 e5 e6` for a new input. Returned JSON contains the exact pairing, reflection involution, two fixed points, Möbius chart, all transformed roots, new twist, both elliptic models, and the rational isogeny witnesses. Historical novelty of the general method of involution-based split-genus-two recognition is not asserted; the delivered new value is an exact specialized automatic certificate for the S3/3-isogeny family.