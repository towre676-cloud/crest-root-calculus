# Exact height-bounded rational-point enumeration for any fully split hyperelliptic curve

**Research continuation, December 10, 2026.** This extension generalizes the Crest–Root six-factor rational-point sieve beyond the special genus-two S3 family. The prime-support argument is elementary and closely related to classical 2-cover descents and S-unit equations. **No claim of historical priority is made.** The resulting algorithm becomes a complete rational-point solver **only when an external, certified global height bound is supplied**. An arbitrary search limit is not enough to claim a complete point list.

## 1. The general split model

Let `g>=1` and let `L_j(a,b)=u_j*a+v_j*b`, `j=1,...,2g+2`, be primitive integer linear forms (`gcd(u_j,v_j)=1`) such that every two have nonzero determinant `D_ij=u_i*v_j-u_j*v_i`. Let `A` be a nonzero integer. Then

\[
Y^2=A\prod_{j=1}^{2g+2}L_j(a,b)
\]

is the homogeneous model of a smooth, squarefree, rationally split hyperelliptic curve in the affine coordinate `x=a/b`, `b>0`. Its affine ordinate is `y=Y/b^(g+1)`. Every rational affine abscissa can be written uniquely as a primitive pair `gcd(a,b)=1`, `b>0`.

Define

\[
S=\{p:p\mid A\prod_{i<j}D_{ij}\}.
\]

The product is a nonzero integer. In the practical engine S is calculated by exact trial factorization of each determinant and A. Computing S can be expensive if input coefficients have enormous hard-to-factor determinants; this cost is separate from the height dependence below.

## 2. Local squareclass support

**Lemma (single-factor parity outside S).** Every rational nonbranch point satisfies

\[
L_j(a,b)=\epsilon_j\delta_j t_j^2,
\quad \epsilon_j\in\{\pm1\},\quad t_j\in\mathbb Z_{>0},
\]

where `delta_j` is a positive squarefree product of primes in S.

**Proof.** Let `p` be outside S. If p divides two different forms `L_i(a,b)` and `L_j(a,b)`, then multiplying these congruences by suitable coefficients shows `p | D_ij*a` and `p | D_ij*b`. Since `gcd(a,b)=1`, p divides D_ij, a contradiction. Therefore p can divide at most one form. The homogeneous point equation is a square, and p does not divide A, so any p-adic valuation of the sole divisible factor is even. Every odd valuation of every L_j is therefore supported in S. QED.

This proof does not use genus two, opposite pairs, a particular automorphism group, Mordell–Weil ranks or a chosen coordinate origin. It applies equally to fully split even-degree models with six, eight, ten or more distinct rational roots.

## 3. Two independent factors recover every rational abscissa

Suppose a separately proved global rational-height bound supplies

\[
H(x)=\max(|a|,b)\le B
\]

for every rational nonbranch point. Choose *any* two distinct factors L_i and L_j; put `x_i=L_i(a,b)` and `x_j=L_j(a,b)`. Their determinant `D=u_i*v_j-u_j*v_i` is nonzero and gives the **exact rational inverse**

\[
\boxed{
 a=\frac{v_jx_i-v_ix_j}{D},\qquad
 b=\frac{-u_jx_i+u_ix_j}{D}.}
\]

By the support lemma, each x_k lies in the complete finite list of signed supported squares of absolute value at most `(|u_k|+|v_k|) B`. Iterate both lists, keep only pairs satisfying the two exact divisibility conditions, `1<=b<=B`, `|a|<=B`, `gcd(|a|,b)=1`, and the original curve equation, tested with integer `isqrt`. The original ordinate is `+/-Y/b^(g+1)`, and branch points and points at infinity must be considered separately.

The module `generic_split_sieve.py` uses exact modular buckets: from

\[
u_i x_j\equiv u_j x_i\pmod D
\]

put `h=gcd(u_i,|D|)`. If `h` does not divide `u_j x_i`, that factor pair is impossible. Otherwise modulo `|D|/h`, `u_i/h` is invertible and determines a **unique candidate residue for x_j**. Exact integer divisibility of both numerators is then checked, so no information is lost by the initial modular filter.

**Theorem (complete finite-height enumeration).** Given the stated split/separability hypotheses and a certified B, this algorithm enumerates **every rational nonbranch point in the global height bound**, independent of which two nonproportional forms are selected. Thus it solves the rational-point problem when the bound is proved to cover all points and exceptional projective charts are added.

**Complexity.** For fixed prime support S, define `C_S=prod_{p in S}(1+p^(-1/2))`. Every supported-square list bounded by T has at most `2 sqrt(T) C_S` signed elements. Therefore, for fixed coefficients, the pair join is `O(B C_S^2)` time and `O(sqrt(B) C_S)` storage, aside from output and factoring the input. The qualifier **fixed S and fixed coefficients** is essential; these constants can grow rapidly with the branch data.

## 4. Independent finite tests

`python -m unittest -v test_generic_split_sieve` performs independent primitive-rational brute-force searches for every tested finite-height box and checks exact equality with the squareclass solver:

- Six rational roots `-6,-5,-1,1,5,6`, with twist A=6. The solver returns both nonbranch points at x=+/-3, y=+/-144.
- **30 randomly selected distinct integral root sets** of even degrees 4,6,8 and signed A, compared to an independent direct O(B^2) search in the full positive-denominator and signed-numerator height box.
- Five signed twists of a six-factor **nonmonic** primitive integral model, plus a second forced factor-pair choice for each.
- **All 15 possible independent factor pairs** of the six-root positive-control curve, with the same exact point output.
- Malformed curves (repeated roots, nonprimitive factors, odd number of factors, zero leading parameter), invalid height and illegal factor indices all fail closed.

A single-process timing control on this host for the nonbranch A=6 curve with 6 roots gave:

| Global height B | Factorized Python | Independent naive enumeration | Speed ratio |
|---:|---:|---:|---:|
| 100 | 0.0060 s | 0.0072 s | 1.19x |
| 300 | 0.0171 s | 0.0697 s | 4.09x |
| 1,000 | 0.1220 s | 0.9348 s | 7.66x |

These are **host-specific illustrative measurements**, not a machine-independent benchmark or generalized performance claim. The C++ specialization in parent PR #54 scales much further for the S3 family.

## 5. Integrating into the other research programs

The generic engine can be used in any Crest–Root, BoundForge or related arithmetic project where a fully split even-degree hyperelliptic model and an independent certified rational-height bound are available. For models split only over a number field, additional ideal-class, unit, and local-norm machinery is needed; **the rational integer solver here does not handle that extension**. For high-rank genus-two curves where no height bound is yet known, the factorization theorem gives necessary local constraints but not an unconditional stopping certificate.

This is a general-purpose *completeness-preserving acceleration*, not a general effective Mordell theorem. Historically known ideas are stated transparently; the research contribution here is an exact, executable, auditable two-linear-form implementation integrated with a large verified S3 instance.

## 6. Execution

```sh
python -m unittest -v test_generic_split_sieve
python generic_split_sieve.py
```

No Sage, PARI, Boost, SymPy or external dependency is necessary for this generic Python test. Source and finite controls are self-contained and can be rerun from a clean checkout. The inherited 350-case S3 proof in PR #54 remains a separate large-scale C++ certificate.
