# A terminating method for curves mapping to the Gaussian quintic

Throughout, let $K=\mathbb Q(i)$ and let $C$ be the smooth projective curve

\[
C\colon y_C^2=f(x_C),\qquad f(T)=T^5-T+1.
\]

The arithmetic input is the independently certified complete list

\[
C(K)=\{\infty\}
\;\cup\;\{(c,\pm1):c=0,1,-1,i,-i\}
\;\cup\;\{(8,\pm181)\}
\;\cup\;\{(7/9,\pm173/243)\}.
\]

Thus $C(K)$ has exactly 15 points. The proof of that input is supplied in the preceding Gaussian-quintic dossier. The scripts in this package check the listed equations and use the completeness result as a theorem. This document proves that a further rational-point calculation terminates whenever its source curve has a nonconstant $K$-morphism to $C$. For hyperelliptic sources in the stated input format, the package also decides whether such a morphism exists.

## 1. Domain and conclusions

The recognition input is a squarefree polynomial $D\in K[x]$ of degree $N\geq5$, defining the smooth projective curve

\[
Y\colon y_Y^2=D(x),\qquad
g_Y=\left\lfloor\frac{N-1}{2}\right\rfloor.
\]

The output of `recognize.py` has either `map_exists: false`, or `map_exists: true` together with a checked map, all of $Y(K)$, its cardinality, and an upper bound for its abscissa height. A false result proves the absence of a nonconstant $K$-morphism from this source to $C$. The result leaves $Y(K)$ unspecified. For example, $y^2=x^5+1$ gives a false result while $(0,1)$ is a rational point on that curve.

If a map is already supplied as $R=U/V\in K(x)$, `gaussian_pullback.py` computes the rational points on the smooth projective normalization of

\[
Z_R\colon y^2=f(R(x)).
\]

It first cancels the common factor of $U,V$ and requires $R$ to be nonconstant. Its census includes the points lying above every pole, together with points at infinity.

All algebra is exact over $K$. The termination proof is mathematical. Runtime and memory for Gröbner elimination can grow substantially with the input.

## 2. The quintic branch divisor

The polynomial $f$ is irreducible over $\mathbb Q$. To see this, reduce modulo 5. A root $\alpha$ of $T^5-T+1$ satisfies $\alpha^5=\alpha-1$. Repeated Frobenius gives

\[
\alpha^{5^j}=\alpha-j.
\]

The least positive $j$ for which this equals $\alpha$ is 5. Every root therefore has degree 5 over $\mathbb F_5$, proving irreducibility of the monic polynomial there and hence over $\mathbb Q$.

For a root $\alpha$ in characteristic zero, $[\mathbb Q(\alpha):\mathbb Q]=5$. The field $K(\alpha)$ has degree at most 10 over $\mathbb Q$, and its degree is divisible by both 5 and 2. It consequently has degree 10. Thus $f$ is also irreducible over $K$.

Moreover,

\[
\operatorname{disc}(f)=2869=19\cdot151,\qquad f(0)=1.
\]

In particular, $C$ has genus two and its only $K$-rational branch point for $x_C\colon C\to\mathbb P^1$ is the point at infinity. These facts also justify the genus-two recognition shortcut below.

## 3. Every map has the tested form

Let $\phi:Y\to C$ be a nonconstant $K$-morphism, and let $\iota_Y$ denote the hyperelliptic involution of $Y$. This involution acts by minus one on the vector space of regular differentials of $Y$. On $C$, the two independent regular differentials are

\[
\omega_0=\frac{dx_C}{y_C},\qquad
\omega_1=\frac{x_C\,dx_C}{y_C}.
\]

Characteristic zero ensures that a nonconstant morphism induces an injective pullback on these differentials. Their pulled-back ratio is invariant under $\iota_Y$, because both numerator and denominator change sign. Hence

\[
\phi^*x_C=\frac{\phi^*\omega_1}{\phi^*\omega_0}
\in K(x).
\]

Write this nonconstant rational function uniquely as $R=U/V$, where $U,V\in K[x]$, $\gcd(U,V)=1$, and $V$ is monic.

The element $\phi^*y_C$ has square $f(R)\in K(x)$. In the quadratic function field $K(Y)=K(x)\oplus y_YK(x)$, such an element is either invariant or anti-invariant under $\iota_Y$. An invariant choice would put both coordinates of the map in $K(x)$, inducing a nonconstant morphism $\mathbb P^1\to C$, which Riemann–Hurwitz excludes. It follows that

\[
\phi^*y_C=y_Y S(x),\qquad S\in K(x).
\]

This also proves $\phi\circ\iota_Y=\iota_C\circ\phi$. Set $W=SV^3$. Substituting the two coordinate functions gives

\[
\boxed{\quad D(x)W(x)^2
=V(x)\bigl(U(x)^5-U(x)V(x)^4+V(x)^5\bigr).\quad} \tag{1}
\]

Here $W$ is a polynomial. If it had a denominator at an irreducible finite polynomial $p$, then

\[
\operatorname{ord}_p(DW^2)
=\operatorname{ord}_p(D)+2\operatorname{ord}_p(W)<0,
\]

because squarefreeness gives $\operatorname{ord}_p(D)\in\{0,1\}$. This contradicts the polynomial right side of (1).

Conversely, any triple of polynomials satisfying (1), with $U/V$ nonconstant and coprime, gives the rational map

\[
(x,y_Y)\longmapsto
\left(\frac{U(x)}{V(x)},\frac{y_YW(x)}{V(x)^3}\right).
\]

It is a nonconstant map on a dense open subset and extends uniquely to a morphism of smooth projective curves. Thus (1), with the stated conditions, is an exact criterion.

## 4. Degree bounds and finite charts

Put $d=\max(\deg U,\deg V)$. The diagram of degree-two hyperelliptic maps shows that $\deg\phi=d$. Equivalently,

\[
[K(Y):K(R)]=2d=[K(Y):K(C)]\,[K(C):K(x_C)]
=2\deg\phi.
\]

Riemann–Hurwitz now gives

\[
2g_Y-2\geq d(2g_C-2)=2d,
\qquad 1\leq d\leq g_Y-1. \tag{2}
\]

For each such $d$, enumerate exact degrees $a=\deg U$ and $b=\deg V$ with $0\leq a,b\leq d$ and $\max(a,b)=d$. The constant numerator is allowed when $b=d$. A zero numerator cannot occur in a nonconstant map.

The corresponding chart uses

\[
U=\sum_{j=0}^{a}u_jx^j,\qquad
V=x^b+\sum_{j=0}^{b-1}v_jx^j.
\]

The degree of the right side of (1) is at most

\[
M(a,b)=\max(5a+b,\ a+5b,\ 6b).
\]

Consequently

\[
\deg W\leq w_{\max}
=\left\lfloor\frac{M(a,b)-N}{2}\right\rfloor. \tag{3}
\]

A negative value discards the chart. Otherwise introduce coefficients $w_0,\ldots,w_{w_{\max}}$ and impose every coefficient of (1). Cancellation of leading terms causes no difficulty because (3) is an upper bound.

Finally introduce one variable $\eta$ and the equation

\[
\eta\,u_a\,\operatorname{Res}_x(U,V)-1=0. \tag{4}
\]

This enforces the exact numerator degree and coprimality. The monic denominator already has its specified degree. The resulting charts include every map and exclude constant maps. Equation (1) forces $W\ne0$ on any surviving chart.

When $d=1$, a map is an isomorphism, so $g_Y=2$. It must biject the rational branch points. Since $C$ has exactly one such point, the source must have exactly one as well. If that source point is infinity, $V$ is constant. If its finite coordinate is $r$, then $V=x-r$. The implementation uses these necessary conditions to omit impossible degree-one charts. The higher-degree charts use the full bounds above.

## 5. Why recognition eventually stops

For fixed smooth curves $Y,C$ of genus at least two, there are finitely many nonconstant morphisms $Y\to C$ over an algebraic closure. This is the fixed-target form of de Franchis–Severi. Its effective formulation over number fields is Theorem 5.7 in §5.3 of Baker, González-Jiménez, González, and Poonen, *Finiteness results for modular curves of genus at least 2*. [Primary reference](https://www-math.mit.edu/~poonen/papers/finiteness.pdf)

Each geometric solution of a chart defines one such morphism. The denominator normalization determines $U,V$ uniquely, the ordinate determines $W$, and (4) determines $\eta$. Therefore each chart has finitely many geometric solutions. Its ideal is either the unit ideal or has dimension zero.

A Gröbner-basis algorithm terminates for each finite polynomial system. With lexicographic order, the zero-dimensional basis supplies a univariate elimination polynomial in the last variable. Its linear factors over $K$ give all possible $K$-values of that variable. Substitute each value and repeat with one fewer variable. There are finitely many roots at each stage and finitely many variables. This enumerates all $K$-solutions of a chart and proves whether the chart has none.

There are finitely many charts by (2) and (3). Finding the first solution establishes the map and suffices for the census. Exhausting all charts establishes the false result. The polynomial-composition check in the implementation is an earlier exact shortcut. It attempts $D=f(P)$ from the leading coefficients and accepts only after checking the complete polynomial identity. If it fails, the finite chart procedure still runs.

## 6. Exhaustive census after recognition

Let $(U,V,W)$ be a verified map. Every point $P\in Y(K)$ maps to one of the 15 known points of $C(K)$. A finite abscissa of $P$ must therefore be a $K$-root of one of

\[
V,\quad U,\quad U-V,\quad U+V,\quad U-iV,\quad U+iV,
\quad U-8V,\quad 9U-7V. \tag{5}
\]

Every polynomial in (5) is nonzero, because $U/V$ is nonconstant. Linear-factor extraction over $K$ produces the finite candidate set. For each candidate $r$, solve $y_Y^2=D(r)$ exactly over $K$. A nonzero square gives the two ordinate signs, zero gives one point, and a nonsquare gives none. This final equation check also handles candidates whose apparent coordinate expressions have poles or cancellations.

There is one rational point at infinity when $N$ is odd. When $N$ is even, the two geometric points at infinity have normalized ordinate satisfying

\[
z^2=\operatorname{LC}(D).
\]

Thus there are two rational points there if the leading coefficient is a square in $K$, and none otherwise. This completes the census. It uses a finite algebraic candidate list and applies to rational points of every height.

For $r=a/b\in K$, choose coprime Gaussian integers $a,b$ and define

\[
H_x(r)=\max(|a|,|b|),\qquad H_x(\infty)=1.
\]

The program records the exact integer

\[
H_x(r)^2=\max(N(a),N(b)).
\]

The maximum over the completed list is an effective height bound. If the list is empty, the program returns the valid conventional bound 1.

## 7. Poles in an explicitly supplied pullback

The equation $y^2=f(U/V)$ can have singularities in an affine or weighted-projective presentation. `gaussian_pullback.py` counts on its smooth projective normalization. At a finite point where $R$ has finite value $c\in\{0,\pm1,\pm i,8,7/9\}$, the value $f(c)$ is a nonzero square. Exactly two rational normalized points lie over that abscissa, with the displayed target ordinates. Ramification of the rational function $R$ at that point does not merge these two branches.

At a pole of $R$, choose a rational local parameter $t$ and write

\[
R=c\,t^{-m}+\text{terms of higher valuation},\qquad c\in K^\times.
\]

Then $f(R)$ has leading term $c^5t^{-5m}$. If $m$ is odd, the quadratic cover has one ramified normalized point, and it is rational. If $m$ is even, its normalized leading ordinate satisfies $z^2=c^5$. There are two rational points exactly when this is a square in $K$, and none otherwise.

For a finite root $r$ of $V$ of multiplicity $m$, write $V=(x-r)^mV_0$. Coprimality gives

\[
c=\frac{U(r)}{V_0(r)}\ne0.
\]

At infinity, a pole occurs when $\deg U>\deg V$, with $m=\deg U-\deg V$ and $c=\operatorname{LC}(U)/\operatorname{LC}(V)$. If infinity is not a pole, its value is 0 when $\deg U<\deg V$, and the leading-coefficient ratio when the degrees agree. The latter cases are checked against the same seven finite target abscissae.

These local calculations account for every boundary point. The resulting normalization is connected. Otherwise $f(R)$ would be a square in $K(x)$, giving a nonconstant map from $\mathbb P^1$ to $C$, again contradicting Riemann–Hurwitz.

## 8. A uniform family with complete counts

For every positive integer $m$, let

\[
C_m\colon y^2=x^{5m}-x^m+1=f(x^m).
\]

It has a nonconstant map to $C$ given by $(x,y)\mapsto(x^m,y)$. The polynomial is squarefree. Indeed a repeated root $x$ would have $x\ne0$, since $f(0)=1$, and would force both $f(x^m)=0$ and $f'(x^m)=0$. This contradicts $\operatorname{disc}(f)\ne0$. Thus

\[
g(C_m)=\left\lfloor\frac{5m-1}{2}\right\rfloor.
\]

For all $m$, the ten affine points with $x\in\{0,\pm1,\pm i\}$ and $y=\pm1$ occur. They are the only points above target abscissae $0,\pm1,\pm i$. If $x^m$ is a Gaussian unit, every finite valuation of $x$ is zero. Hence $x\in\mathbb Z[i]^\times=\mu_4=\{\pm1,\pm i\}$. Conversely, every element of $\mu_4$ has its $m$-th power in $\mu_4$, and $f$ is identically 1 on these four values. The exponent map on $\mu_4$ can redistribute these four abscissae among the target values, while preserving their total number.

For the target abscissa 8, put $\pi=1+i$. Since

\[
8=i\pi^6,
\]

the equation $x^m=8$ requires $m\mid6$. Writing $x=\zeta\pi^{6/m}$ with $\zeta\in\mu_4$, its remaining condition is $\zeta^m=i$. The possibilities are

| $m$ | Solutions of $x^m=8$ in $K$ |
|---|---|
| 1 | $x=8$ |
| 2 | none, since a square in $\mu_4$ cannot equal $i$ |
| 3 | $x=2$ |
| 6 | none, for the same unit obstruction |
| Any other positive integer | none, by the valuation at $1+i$ |

Each solution contributes the two ordinates $\pm181$.

For the target abscissa $7/9$, the rational prime 7 is inert in $\mathbb Z[i]$, because $-1$ is a nonsquare modulo 7. Its valuation in $7/9$ is 1. Therefore $x^m=7/9$ has no solution for $m\geq2$. When $m=1$, its solution is $x=7/9$, contributing the ordinates $\pm173/243$.

At infinity, the degree $5m$ is odd exactly when $m$ is odd. This gives one point for odd $m$. For even $m$, the leading coefficient 1 gives two points with normalized ordinates $\pm1$. Consequently the following formulas hold for every positive integer $m$.

| Exponent | Complete number of points | Largest abscissa height | Stored squared height |
|---|---:|---:|---:|
| $m=1$ | 15 | 9 | 81 |
| $m=3$ | 13 | 2 | 4 |
| $m$ even | 12 | 1 | 1 |
| $m\geq5$ odd | 11 | 1 | 1 |

For $m=1$, the maximum height comes from $7/9$. For $m=3$, it comes from $x=2$. The remaining cases have only $0$, the four roots of unity, and the points at infinity as abscissae. These bounds and counts are uniform in $m$.

## 9. Beyond hyperelliptic inputs

For any smooth projective geometrically integral source $Y/K$, a supplied nonconstant morphism to the solved $C$ gives a finite computation of $Y(K)$. Compute the fibers of the 15 points and solve their zero-dimensional schemes over $K$.

The effective de Franchis–Severi theorem also gives a terminating recognition method in principle for general sources. It computes the finitely many target-map pairs of genus at least two up to $K$-isomorphism. Comparing their targets with the fixed $C$ identifies the required morphisms. The present code implements the explicit hyperelliptic coefficient procedure described above. The general theorem provides a larger mathematical scope for a future implementation. [Primary reference, Theorem 5.7](https://www-math.mit.edu/~poonen/papers/finiteness.pdf)

The established stopping statement applies to curves admitting a nonconstant $K$-map to $C$. When recognition finds no such map, the source curve still requires another rational-point method. A universal algorithm for arbitrary curves of genus at least two would need an additional argument covering those inputs. The general effective-Mordell goal remains beyond the theorem proved in this package.

## 10. Replay and examples

Python 3 and SymPy are sufficient. The ZIP contains both core scripts, this proof, examples, and independent verifiers. Coefficient lists are in ascending powers. A Gaussian coefficient can be written as a two-item list of its real and imaginary rational parts.

```sh
python verify.py
python recognize.py inputs/reciprocal.json
python recognize.py inputs/no_map.json
python gaussian_pullback.py inputs/even_nonsplit_pole.json
python gaussian_pullback.py --power 3
```

`verify_family.py` checks the exact point lists and height formula for all exponents from 1 through 30, covering every case, together with the polynomial and unit identities used in the proof. The proof in §8 establishes the result for every exponent. `verify_examples.py` checks coordinate changes, a negative recognition result, cancellation of common factors, and the finite-pole and infinity cases. `examples.json` records their expected outputs. These tests support the implementation and the theorem supplies its all-height completeness.
