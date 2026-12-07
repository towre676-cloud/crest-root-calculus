# Three normalized point lists from four central values

Let the root forms, quartic maps, quadratic character decomposition and torsion/trace tests be those of the canonical quadratic descent. The remaining records for each of the three targets below admit rational four-form elliptic covers for which a rank-zero certificate is decisive. Canonical global minimal Weierstrass coefficients identify the exact rational character curves appearing in the descent.

| Target (s,d,c) | Minimal coefficients [a1,a2,a3,a4,a6] | Conductor | Cutoff | Strict interval for L(E,1) |
|---|---|---:|---:|---|
| (13,−7,−10) | [0,1,0,−9955914038509520033,12064315859833573323957408063] | 16935992673600 | 9824641 | (10.60,12.22) |
| (13,−7,−10) | [0,1,0,−414142146241633,−2968540859463658955137] | 16935992673600 | 9824641 | (3.55,5.17) |
| (15,5,1) | [1,1,1,−40233744590813,−90226657280971117969] | 17623637850 | 359183 | (0.97,0.99) |
| (16,2,1) | [0,−1,0,−3628549913728336,80564074953820066767040] | 359958159120 | 1623286 | (1.97,2.01) |

All four global root numbers are +1. Set $r=\exp(-2\pi/\sqrt{N})$. Splitting the Mellin integral for the modular newform at its Fricke fixed height $1/\sqrt{N}$ gives two equal integrals by the functional equation. Integration term by term gives $L(E,1)=2\sum_{n\ge1} a_n r^n/n$. At a good prime the two Euler roots have absolute value $\sqrt p$, so $|a_{p^k}|\le(k+1)p^{k/2}$. The bad Euler factors satisfy the same bound. Multiplicativity and the divisor pairing inequality give $|a_n|\le \tau(n)\sqrt n\le 2n$. After the indicated truncation at $M$ the absolute error is at most $4r^{M+1}/(1-r)$. PARI computes the exact integer coefficients, and Arb encloses the partial sum by Horner evaluation at 96 bits, as well as the tail bound. The enclosing intervals exclude zero. For elliptic curves over the rationals, modularity and the analytic-rank-zero theorem of Gross–Zagier and Kolyvagin imply algebraic rank zero.

The verifier regenerates the original squareclass paths and checks them by the independent affine-linear enumeration. On each residual path it examines the fifteen choices of four forms, tests whether their product squareclass has a rational representative, constructs the elliptic model and its quadratic twist, and compares their minimal models with the four certified curves. It preserves the descent's existing zero-rank certificates. When both characters have rank zero, the existing proof enumerates elliptic torsion over the quadratic field and pulls back all possible abscissae. When one character has rank zero, the existing torsion-translation proof constrains a nonrational abscissa and its conjugate; the norm squareclasses determine which two-torsion translations can occur. The intersections and exact field-square tests in the canonical finishing routine now resolve every residual path of these targets. The critical change is the extra algebraic rank-zero input, so neither increasing a point-search height nor assuming finiteness of a Tate–Shafarevich group is needed.

| Target | Previously unresolved paths | Complete finite abscissae in the normalized quintic chart | Projective points |
|---|---:|---|---:|
| (13,−7,−10) | 96 | −1/25, −12/143, −12/157, −13/157, −13/168 | 6 |
| (15,5,1) | 12 | −1/14, −1/15, −1/29, −14/195, −14/211, −15/211, −15/224, 0 | 12 |
| (16,2,1) | 6 | −1/15, −1/16, −1/31, −15/224, −15/241, −16/241, −16/255, 0 | 12 |

The ordinate counts come from exact quadratic-field root extraction in each fibre and the single point at infinity on the quintic. Additional census rows require separate model and field transfer certificates. The script takes the existing field-descent directory as an optional argument and runs with Python, cypari2 and python-flint.

```sh
python research/field-descent/fixed-locus/central_value_target.py
```
