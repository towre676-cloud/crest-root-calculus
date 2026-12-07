# Seed 2 over the real quadratic field of discriminant 13

**Theorem.** For the census row with seed 2 and field $K=\mathbb Q(\sqrt{13})$, the complete list consists of infinity and the five affine points
$$
(x,0),\quad x\in\{-1/27,-13/168,-13/183,-14/183,-14/195\}.
$$
The input quintic in ascending coefficient order is
$$
[99372,8049132,253496331,3909106494,29659059063,88865070840].
$$

**Reduction to one rational twist.** Set $s=14$ and use the six ordered forms of the standard $F_s$ sextic model, with $v=s+1/x$. The normalized model over $K$ has scale 3. The recovered Pass VI four-form and trace algorithm, rerun directly for this input, finds twelve global square-class paths. On every path there is a four-form trace condition with no permissible nonrational transformation. Thus every abscissa is rational. For $v\in\mathbb P^1(\mathbb Q)$, a rational nonzero sextic value is a square over $K$ exactly when its rational square class is 1 or 13. The two rational curves to examine have scales 3 and 39. Scale 3 is the established seed-2 rational census theorem, with exactly the six branch points. We prove the missing scale-39 case below. The verifier also checks the existing rational list and the field model.

**The six paths for scale 39.** Use the archived homogeneous six-form descent over $\mathbb Q$, using the bad primes $2,3,5,7,13,61$, the real signs and good primes up to 47. The factors are primitive. Away from the indicated support, at most one vanishes modulo any prime on a primitive input; the product-square condition then gives even valuation. Encode each ratio relative to the last factor in the ordered square-class basis $(-1,2,3,5,7,13,61)$, using bit 0 for $-1$. The resulting six paths form a single orbit under $(A,B)\mapsto(A-B,-B)$ and $(A,B)\mapsto(B,B-A)$. The verifier derives both signed permutations of the six individual forms directly, renormalizes by the last class and checks exact equality with the six-path set. It suffices to treat the representative $(0,83,64,104,95,0)$. The product of the forms at indices $0,1,2,4$, numbered from zero, has class $h=915$.

**Four-form elliptic quotient.** On a nonbranch point in the affine chart write the fourth selected form as $a v+b$ and the other three as $u_jv+t_j$. The path condition gives a rational $Z$ with
$$
 Z^2=h(a v+b)\prod_j(u_jv+t_j).
$$
The point at sextic infinity is inadmissible for this rational twist because its homogeneous leading coefficient has square class 39. Set $d_j=a t_j-bu_j$, $L=ah\prod_jd_j=9873896760$, and
$$
 X=\frac{L}{av+b},\qquad Y=\frac{La^2Z}{(av+b)^2}.
$$
Then $Y^2=\prod_j(X+Lu_j/d_j)$. The roots are $-58773195,53955720,5119798320$. Translate by the smallest root and divide the differences by $39^2$, rescaling the ordinate by $39^3$. This gives
$$
E:\quad y^2=x(x-74115)(x-3404715).
$$
The identities $74115=915\cdot9^2$ and $3404715=915\cdot61^2$, with $915=3\cdot5\cdot61$, identify $E$ as the quadratic twist by 915 of $y^2=x(x-9^2)(x-61^2)$. On the same path, forms $(2,3,4,5)$ give its twist by $33306$. Both central values are bounded strictly above zero using one shared table of base Fourier coefficients and the individual ramified Euler factors. [Family formula and proof](TWIST_FAMILIES.md).

A nonbranch point has nonzero ordinate and maps to a finite point away from its two-torsion. The good-reduction orders at 11 and 17 are 16 and 20. Rational torsion injects at these good odd primes, so $E(\mathbb Q)_{\rm tors}$ has order four, exhausted by the visible two-torsion. The analytic computation below proves rank zero.

**A certificate of nonvanishing using only integer arithmetic.** Write $r=74115=3^5\cdot5\cdot61$, $s'=3404715=3\cdot5\cdot61^3$, so $s'-r=2^3\cdot3\cdot5^2\cdot7\cdot13\cdot61$. Primes 7 and 13 give multiplicative reduction, with conductor exponent one. At 3, 5 and 61, twisting by that prime gives the integral roots $0,r/p,s'/p$ with precisely two colliding modulo $p$. The twist is multiplicative. Undoing a ramified quadratic twist at an odd prime gives tame additive, potentially multiplicative reduction with conductor exponent two: inertia acts through a nontrivial tame quadratic character times the original unipotent representation, so there are no invariant vectors and the Swan conductor is zero. At 2, the integral cubic has minimal discriminant valuation 10 (strictly less than 12) and $v_2(j)=2$. Its reduction is additive and its local Euler factor is 1. The uniform bound $v_2(N)\le8$ thus leaves a safe superset of conductors
$$
 N=76187475\cdot 2^k,\qquad 0\le k\le8.
$$
The odd part is $3^2\cdot5^2\cdot7\cdot13\cdot61^2$. All other primes are good.

By modularity there is a normalized weight-two newform $f(z)=\sum_{n\ge1}a_ne^{2\pi inz}$ with these elliptic Euler coefficients and conductor $N$. Put $q=e^{-2\pi/\sqrt N}$. The Fricke transformation gives $f(i/\sqrt N)=\epsilon f(i/\sqrt N)$, where $\epsilon$ is the analytic root number. A nonzero value at this point certifies $\epsilon=+1$. Splitting the Mellin integral at the fixed point then gives $L(E,1)=2\sum a_nq^n/n$.

For good and odd bad primes the verifier counts the points on the reduced cubic, allowing singular reductions in the odd bad cases. The trace is the negative sum of the quadratic character of the cubic. At 2 it sets $a_2=0$. Hecke recurrences and multiplicativity give every $a_n$ through $m=500000$. The bound $|a_n|\le d(n)\sqrt n\le2n$ follows from Hasse's bound on the roots of the good Euler quadratics and the bad Euler factors. Therefore the absolute remainders of the two sums $\sum a_nq^n$ and $2\sum a_n q^n/n$ are bounded by
$$
2q^{m+1}\left(\frac{m+1}{1-q}+\frac{q}{(1-q)^2}\right),\qquad
4q^{m+1}/(1-q).
$$
The verifier bounds $\pi$ using Machin's identity and alternating arctangent sums, encloses the square root by integer square roots, and bounds the exponential by alternating Taylor sums at the rational endpoints. Fixed-point multiplication rounded outwards at scale $10^{35}$ bounds every power and each partial sum. All nine candidate conductors yield $f(i/\sqrt N)>165$ and $2<2\sum a_nq^n/n<5$. Thus for the actual conductor the sign is positive and $L(E,1)\ne0$. At $N=1218999600$ the central interval lies strictly between 3.50 and 3.51. The argument uses modularity and the unconditional analytic-rank-zero implication of Gross–Zagier and Kolyvagin. It makes no BSD assumption. This proves $E(\mathbb Q)=E[2](\mathbb Q)$, excluding all nonbranch rational points on all six paths for the 39 twist.

Run `python rational14.py` with assertions enabled and a C++17 compiler on PATH. The program builds its coefficient generator in a temporary directory, independently checks all odd prime traces below 999 by direct enumeration, reruns the coverings, and verifies the final points on the input equation. The two primary theorem inputs are modularity of elliptic curves over $\mathbb Q$ and the analytic-rank-zero theorem. For the local conductor bounds and normalization of the L-series see MIT 18.783, Lectures 24–25, and J. Cremona, *Algorithms for Modular Elliptic Curves*, chapters II–III.

The already certified scale-3 rational input also admits a short independent PARI rank check. Its six paths form one orbit; representative masks are $(0,83,64,104,127,0)$. For the indices $(1,2,3,4)$ the same projection has $h=3, L=34496280$ and translated roots divided by $39^2$ equal to $(0,1647,11895)$. In GP, with $r=1647,s=11895$, the command `ellrank(ellinit([0,-(r+s),0,r*s,0]))` gives rank bounds $[0,0]$ and two residual Selmer dimensions. The good reductions at 11 and 17 have orders 12 and 20. The image of a nonbranch point again cannot be torsion.
