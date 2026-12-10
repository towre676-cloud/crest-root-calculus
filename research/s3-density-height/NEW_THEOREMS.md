# The character-density atlas and the squarefree-twist stopping theorem

**Crest–Root calculus — verified continuation, 9 December 2026**  
Scope: the 97 rational $S_3$ branch shapes indexed by integers $4\le q\le100$.  
Status: algebraic proofs plus exact finite certificates; *not* a peer-reviewed originality or general effective-Mordell claim.

## Principal results

1. A finite 2-Selmer signature atlas classifies **all 152,192 quadratic-character states** for the 194 signed prime-twist families (97 values of $q$, each sign). Their complete local images are supported by **3,492 independently verified local Kummer groups**. Across all states, **31,373** have Selmer dimension two, and **94,061** have dimension at most three. Each state is an exact, equally frequent congruence cylinder, not an experimentally sampled collection of primes.
2. A **uniform in the quadratic twist** height theorem gives an explicit bound $H(w)\le B_q$ for *every* rational point whenever the corresponding elliptic quotient has rational rank at most one. The $8\times8$ Sylvester-adjugate certificates and integer bounds were generated at **all 97 shapes** and separately checked without the producing computer-algebra system.
3. The bound gives a uniform **effective squarefree-twist cutoff** $T_q$ for each $q$: if $A$ is signed squarefree, $|A|>T_q$ and $\dim\operatorname{Sel}_2(E_{q,A})\le3$, then the genus-two curve has **precisely six rational Weierstrass points**. There is no hypothesis on the prime factorization pattern of $A$ beyond squarefreeness.
4. By combining the finite local-signature atlas, the cutoff and Dirichlet's theorem, the **certified lower natural prime density** of complete six-point curves for each of the 194 signed families is explicitly computed. The minimum in the stated grid is **$127/512=24.8046875\%$**, at $(q,\operatorname{sign})=(83,+)$. The mean of the 194 individual lower-density fractions is about 61.265%; that mean is *not* one global density.
5. A completely independent **finite all-heights exhaustion** closes **46** previously open Selmer-dimension-three twists at $q=5$, and **49** at $q=7$. The rational Fricke inversion transfers them to 46 twists at $q=9$ and 49 at $q=6$, so the frozen **3,724-equation** finite panel advances from 1,061 to **1,251 complete labeled six-point lists**. The remaining 1,501 Selmer-dimension-three cases and 972 higher-Selmer cases are not closed by the finite sweep.

## 1. Curves, elliptic quotient and rational $S_3$ action

For integer $q\ge4$ let $m=m(q)$ be the smallest positive integer making

$$
r_1=mq,\qquad r_2=m\frac{q+3}{q-1},\qquad
r_3=m\frac{q-3}{q+1}
$$

integers. The three $r_i$ are positive, unequal, and $r_1>r_2>r_3$. For nonzero rational $A$ define the smooth projective genus-two curve

$$
C_{q,A}:\quad y^2=A\prod_{i=1}^3(z^2-r_i^2).
$$

It has six rational Weierstrass points $(\pm r_i,0)$. Its degree-two quotient is the elliptic curve

$$
E_{q,A}:\quad Y^2=\prod_{i=1}^3(X-Ar_i^2),
\qquad(z,y)\mapsto(Az^2,Ay).
$$

The earlier exact monodromy/isogeny theorem proves the rational automorphisms

$$
\sigma(w,y)=(-w,y),\qquad
\rho(w,y)=\left(\frac{w+3}{1-w},-\frac{8y}{(1-w)^3}\right),
\qquad w=z/m,
$$

where the displayed formula uses $y$ in the appropriately scaled sextic coordinate (the $y$-factor is unchanged when the original $z$ equation is rewritten in $w=z/m$ with the factor $m^6$ absorbed into its right side). They satisfy $\rho^3=\sigma^2=1$ and $\sigma\rho\sigma=\rho^{-1}$.

**Rational fundamental-domain lemma.** Every $w\in\mathbb P^1(\mathbb Q)$ has an $S_3$-conjugate in $[0,1]$. First replace $w$ by $-w$ if necessary, so $w\ge0$; if $1<w<3$, use $-\rho^2(w)=(3-w)/(w+1)\in(0,1)$; if $w\ge3$, use $\rho^2(w)=(w-3)/(w+1)\in[0,1)$. The exceptional value $w=\infty$ maps to $1$. Rational points are transported to rational points because the full automorphisms are over $\mathbb Q$.

Thus, to exclude nonbranch rational points, it suffices to search primitive fractions $w=a/b$ with

$$0\le a\le b,\quad b>0,\quad\gcd(a,b)=1.$$

## 2. A uniform height bound for elliptic rank at most one

**Theorem A (rank-one height ceiling).** Fix $q$ and its normalized elliptic quartic-duplication polynomials $F_q,G_q$. The exact certificates construct an integer $C_{4,q}\ge1$ such that

$$\boxed{H(w)^{18}\le16^{15}C_{4,q}^5}$$

for the rational normalized $w=z/m$ coordinate of every point on $C_{q,A}(\mathbb Q)$ whenever $\operatorname{rank}E_{q,A}(\mathbb Q)\le1$. The constant is **independent of $A$**. Put

$$\boxed{B_q=\left\lfloor(16^{15}C_{4,q}^5)^{1/18}\right\rfloor.}$$

**Proof, including the integral trust boundary.** In the rational coordinate $u=w^2$ the elliptic quotient has cubic $v^2=A\prod(u-s_i)$, where $s_i=(r_i/m)^2$; its duplication map is independent of $A$:

$$
\operatorname{dup}(u)=\frac{u^4-2a_4u^2-8a_6u+a_4^2-4a_2a_6}
{4(u^3+a_2u^2+a_4u+a_6)},
$$

with $(a_2,a_4,a_6)=(-\sum s_i,\sum_{i<j}s_is_j,-\prod s_i)$. Clear common denominators and remove the joint polynomial content to obtain **primitive integral homogeneous quartics** $F_q(a,b),G_q(a,b)$. Their Sylvester matrix of degree-three multipliers is an explicit $8\times8$ integer matrix $S$ taking pairs of homogeneous cubics to homogeneous septics. The adjugate identity $S\operatorname{adj}(S)=\det(S)I$ and cancellation of the common gcd produce integral cubic pairs $U_a,V_a$ and $U_b,V_b$ with a **common** positive integer multiplier $M$:

$$
U_aF_q+V_aG_q=Ma^7,\qquad
U_bF_q+V_bG_q=Mb^7.
$$

Every coefficient is included in `height_oracle_4_100.json` and independently multiplied by `verify_height_oracle.py`. For primitive $(a,b)$ these identities imply
$\gcd(F_q(a,b),G_q(a,b))\mid M$. Let $C_+$ be the larger of the two quartic coefficient $\ell^1$ norms and let $C_-$ be the larger sum of absolute coefficients of either of the two cubic multiplier pairs. Then

$$
C_-^{-1}H(u)^4\le H(\operatorname{dup}(u))\le C_+H(u)^4,
\qquad C_{4,q}=\max(C_+,C_-).
$$

This is exact for projective heights, including the case $u=\infty$; no numerical approximation is used. Telescoping the duplication height formula gives

$$
\left|2\hat h(Q)-h(u(Q))\right|\le\tfrac13\log C_{4,q}.
$$

The order-three action has no invariant holomorphic differential. Therefore $1+\rho_*+\rho_*^2=0$ on $J(C)$ (an endomorphism in characteristic zero with zero differential is zero). The three elliptic images $Q_0,Q_1,Q_2$ of a rational curve point under $1,\rho,\rho^2$ have sum in rational two-torsion. If the elliptic rational rank is at most one, their free Mordell–Weil coordinates are three integers $n_0,n_1,n_2$ with $n_0+n_1+n_2=0$. Consequently $\max\hat h(Q_i)\ge4\min\hat h(Q_i)$. The fractional-linear $S_3$ transformations and their inverses have integral matrices of determinant four and coefficient maximum three, so each projective height satisfies $\frac14H(w)\le H(\rho^i(w))\le4H(w)$. Hence each $h(u_i)$ differs from $2h(w)$ by at most $\log16$. Writing $c=\log16+(\log C_{4,q})/3$ yields

$$h(w)+\tfrac12c\ge4(h(w)-\tfrac12c),
\qquad h(w)\le\tfrac56c.$$

Exponentiating and clearing logarithms gives the claimed integer inequality. QED.

The implementation independently reproduces all 97 quartic coefficient arrays, both complete degree-seven Bézout identities, their norm constants and the exact floor of each 18th root. At $q=13$ and $q=23$ the certificates reproduce the earlier predecessor **coefficient arrays and numerical bounds exactly**, not just at sampled points.

## 3. The effective squarefree-twist cutoff

**Theorem B (twist cutoff).** For fixed $q$, set

$$
\boxed{T_q=B_q^6\prod_{i=1}^3\max\{r_i^2,\,|m^2-r_i^2|\}.}
$$

If $A\in\mathbb Z$ is a signed **squarefree** integer, $|A|>T_q$, and $\operatorname{rank}E_{q,A}(\mathbb Q)\le1$, then

$$\boxed{C_{q,A}(\mathbb Q)=\{(\pm r_1,0),(\pm r_2,0),(\pm r_3,0)\}.}$$

**Proof.** Any hypothetical rational nonbranch point has an $S_3$ conjugate $w=a/b$ with $0\le a\le b\le B_q$. Let

$$N(a,b)=\prod_{i=1}^3(m^2a^2-r_i^2b^2)\in\mathbb Z\setminus\{0\}.$$

The curve equation says $A N(a,b)=y^2b^6$ is a square in $\mathbb Q$. Since $A$ is signed squarefree and $N$ is integral, unique factorization implies $|A|\mid |N|$. For $t=(a/b)^2\in[0,1]$ the function $|m^2t-r_i^2|$ is bounded by its maximum at the endpoints. Consequently

$$|N(a,b)|\le b^6\prod_i\max(r_i^2,|m^2-r_i^2|)\le T_q.$$

This contradicts $|A|>T_q$. Every remaining rational point lies at a branch root. For nontrivial signed squarefree $A$, neither rational points at infinity (which would require $A$ square) nor the $z=0$ points (which would require $-A$ square) can arise. QED.

The complete 97-row table of $B_q,T_q$ is in `twist_cutoff_prime_density_4_100.json` and CSV, with a standard-library checker that **does not import the generating programs**.

This theorem needs **no rational torsion classification** for the target twist. It also covers composite squarefree $A$ and gives a fully explicit stopping criterion once an elliptic rank upper bound is certified. It does not assert that rank $\le1$ for every twist.

## 4. Complete character signatures and exact positive prime densities

Let $S_q$ be the odd prime divisors of the products $r_i^2-r_j^2$, and put

$$M_q=8\prod_{\ell\in S_q}\ell,\qquad
G_q=(\mathbb Z/8\mathbb Z)^\times\times\prod_{\ell\in S_q}\{\pm1\}.
$$

For a positive prime $p\nmid M_q$, its **quadratic-character signature** is

$$\bigl(p\bmod8,\ (p/\ell)_{\ell\in S_q}\bigr)\in G_q.$$

It has $|G_q|=4\cdot2^{|S_q|}$ possibilities; every one represents exactly $\varphi(M_q)/|G_q|$ reduced residue classes modulo $M_q$, and hence has prime density $1/|G_q|$ by CRT and Dirichlet. The signed twist parameter is $A=\epsilon p$ with $\epsilon\in\{+1,-1\}$ fixed.

**Theorem C (complete local-character transport).** The full rational $2$-Selmer dimension of $E_{q,\epsilon p}$ depends only on $(q,\epsilon)$ and the character signature of $p$.

At every odd fixed bad prime $\ell\mid M_q$, local quadratic isomorphisms reduce $p$ to either square or nonsquare unit; at $2$, there are four odd unit squareclasses. The complete local Kummer quotient $E(\mathbb Q_\ell)/2$ has dimension $2$ for odd $\ell$, and $3$ at $2$ because full rational $2$-torsion is present. The **3,492** explicit old-place groups in the certificate span these exact dimensions, with each individual local point independently rechecked. At the *new* twist prime $p$, each difference of distinct elliptic branch roots has valuation one, so the rational $2$-torsion Kummer vectors span the entire two-dimensional local quotient. Their unit coordinates are quadratic characters of fixed branch-root differences, determined by the signature via quadratic reciprocity; the formal new global generator has valuation one. The real Kummer image depends only on $\epsilon$. Away from these places the global squareclass coordinates satisfy the full unramified Kummer condition at good reduction. Thus the entire global GF(2) constraint matrix is determined by the signature, and so is its nullity, $\dim\operatorname{Sel}_2$.

The complete atlas has **152,192 signatures** over $q=4,\ldots,100$ and both signs. Of those, 31,373 have Selmer dimension exactly two, and 94,061 have dimension at most three. The implementation was checked against (i) all 1,178 prime-twist records in the independently validated original 3,724-input survey, (ii) all 768 dimension comparisons for the old $q=5,q=9$ reduced residues modulo 840, (iii) all 194 original prime-progression seeds, and (iv) 1,536 new full local-descent recomputations using *actual primes* representing every signature of $q=4,5,9,13,23,83$.

**Corollary (exact density of the effective rank-at-most-one sufficient criterion).** Let

$$
\delta_{q,\epsilon}=\frac{\#\{g\in G_q:\ \dim\operatorname{Sel}_2(E_{q,\epsilon,g})\le3\}}{|G_q|}.
$$

For all sufficiently large primes $p$ in each successful signature (namely, $p>T_q$), Theorem B proves the complete rational six-point list. Hence

$$\boxed{\liminf_{X\to\infty}\frac{\#\{p\le X: C_{q,\epsilon p}(\mathbb Q)\text{ has exactly six points}\}}{\pi(X)}\ge\delta_{q,\epsilon}.}$$

The density $\delta$ of the **certificate-success subset** is exactly computed; equality with the *actual* density of all six-point twists is not asserted. The table below samples the exact atlas:

| Shape | Positive prime $\delta_{q,+}$ | Negative prime $\delta_{q,-}$ |
|---|---:|---:|
| $q=5$ | $25/32=78.125\%$ | $23/32=71.875\%$ |
| $q=7$ | $43/64=67.1875\%$ | $46/64=71.875\%$ |
| $q=13$ | $93/128=72.65625\%$ | $97/128=75.78125\%$ |
| $q=23$ | $284/512=55.46875\%$ | $352/512=68.75\%$ |
| $q=83$ | $127/512=24.8046875\%$ | $249/512=48.6328125\%$ |

The **smallest** of the 194 sufficient-criterion densities is $127/512$ at $(83,+)$, so every one of these 194 signed families has a certified lower density of at least $24.8046875\%$.

## 5. Closing all small signed twists at $q=5$ and $q=7$ with Selmer dimension three

The height bounds are **small enough** at two shapes to perform complete integer enumeration for every previously open dimension-three twist in the original $|A|\le80$ panel.

**Theorem D (95 newly complete primary lists).** For $q=5$ the integral roots are $(15,6,1)$, $m=3$ and $B_5=52,129$. There are 46 previously unresolved signed-squarefree twists $A$ with $\dim\operatorname{Sel}_2(E_{5,A})=3$. All have exactly six rational Weierstrass points. For $q=7$ the roots are $(42,10,3)$, $m=6$ and $B_7=111,662$. The analogous 49 twists also have exactly six rational Weierstrass points. These statements hold at **all rational heights**.

**Proof by exact finite exhaustion.** Every nonbranch rational point has a representative $w=a/b\in[0,1]$ with $0<a\le b\le B_q$, gcd$(a,b)=1$. Because $r_1,r_2>m>r_3$, the sign of

$$N_q(a,b)=\prod_i(m^2a^2-r_i^2b^2)$$

is negative when $a/b<r_3/m$ and positive when $a/b>r_3/m$; branch equality is excluded. For a prescribed signed squarefree twist $A$, a rational point therefore requires $A\,N_q(a,b)$ to be a rational integer square. The two exhaustive implementations prefilter every possible pair using the *necessary* tests

$$\left(\frac{A N_q(a,b)}\ell\right)\in\{0,1\}$$

at the same **24 explicit good primes**

`83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199`.

Since each prime exceeds the absolute values of the twists, no modulus divides $A$. Zero Legendre values are retained, so the filter cannot discard a rational point because of a root congruence. The primary implementation uses a shared character trie and packed 64-bit residue masks. The independent implementation filters twists separately and checks the terminal integer square condition with `boost::multiprecision::cpp_int` rather than the primary signed 128-bit arithmetic. Both cover **every** $b$ and every primitive $a$ in the given height box, without sampling.

Their exact outputs agree:

| Shape | Twist cases | All modular survivors | Primitive survivors | Exact extra rational points |
|---|---:|---:|---:|---:|
| $q=5$ | 46 | 3,111 | 1,872 | **0** |
| $q=7$, $1\le b\le40,000$ | 49 | 3,546 | 2,182 | **0** |
| $q=7$, $40,001\le b\le80,000$ | 49 | 10,894 | 6,662 | **0** |
| $q=7$, $80,001\le b\le111,662$ | 49 | 13,885 | 8,485 | **0** |
| **$q=7$ total** | **49** | **28,325** | **17,329** | **0** |

The signed 128-bit primary arithmetic is safe: for $q=7$, $|N|$ throughout the box is bounded by less than $2^{127}/7$, and for $q=5$ it is smaller still. The independent arbitrary-precision implementation checks the same terminal candidates without that representation assumption.

The previously proved Fricke inversion $q\mapsto3(q+1)/(q-3)$ identifies $q=5$ with $q=9$ and $q=7$ with $q=6$, exchanging the sign of the twist. Thus these 95 primary completed lists give **190 completed labeled entries** in the frozen 3,724-input grid. Combined with the prior 1,061 dimension-two completions, the new total is **1,251 labeled complete point lists**, namely 87/98 at $q=5$ and $q=9$, and 80/98 at $q=6$ and $q=7$. Of the original 1,691 dimension-three input cases, 1,501 remain open. The 807 dimension-four, 156 dimension-five and nine dimension-six cases remain outside this theorem. No global pairwise isomorphism classification is asserted.

## 6. Verification scope and limitations

The mathematical arguments use established local Kummer theory, Mordell–Weil finite generation and canonical heights, rational automorphism actions on Jacobians, and Dirichlet's theorem. The *finite* certificates are conventional integer and modular computations, not Lean kernel proofs. There is no assertion of historical priority for the general split-Jacobian, twisted-rank or large-twist principles.

The source and verifier separation is deliberate:

- `character_atlas.py` enumerates all character signatures without constructing very large primes; `make_local_witnesses.py` exposes all old-place local image bases; `verify_local_witnesses.py` recomputes **3,492 full local-image spans** by independent local arithmetic.
- `test_character_atlas.py` compares 1,178 prior prime twists, 768 published residue dimensions and 194 earlier progression seeds. `test_actual_prime_representatives.py` produces **1,536** separate actual-prime comparisons over six q-values, including q=83.
- `height_oracle.py` uses exact SymPy Sylvester adjugates. `verify_height_oracle.py` uses **only Python's standard library**, independently rederives the quartic coefficients, checks both septics, all 97 constants and the exact integer 18th-root interval. Both $q=13$ and $q=23$ agree with the earlier source's complete coefficient arrays.
- `make_twist_cutoff.py` and `verify_twist_cutoff.py` calculate and independently check the 97 cutoffs and 194 rank-at-most-one density fractions.
- The two independent C++ finite sieves at each of $q=5$ and $q=7$ are accompanied by the exact 46/49 source A lists, the three bounded q=7 denominator sectors, their end-of-run counts, and compilation/replay commands. The 24-prime sieve is a **necessary** test followed by a strict exact square test; its correctness is not inferred from a heuristic count.
- The prior full 3,724-record JSON and its independent validator are preserved from the preceding research packet. Only input cases documented there are credited as pre-existing rank bounds.

### Open mathematical targets

The 1,501 other dimension-three finite cases now have effective height ceilings, but often too high for direct scanning. The next bottleneck is a **certificate-producing CRT two-cover sieve** that can exclude finite rational points in polynomial time in $\log B_q$, or an explicit saturated one-dimensional elliptic Mordell–Weil basis where available. A second priority is to compress the character atlas into symbolic arithmetic formulae valid for unbounded rational $q$, rather than only the 97 certified integer parameters. The characteristic-$p$ geometry and the remaining 972 higher-Selmer curves require other methods. None of these is claimed complete here.