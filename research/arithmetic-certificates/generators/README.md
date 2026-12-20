# Generators for 382 Crest–Root twists

20 December 2026 · Arithmetic research note and exact certificates

## Theorem

Consider the 388 labelled elliptic curves specified by the three point tables in this directory. On **382 curves** the recorded point generates the free part of the rational Mordell–Weil group. The group is

$$
E(\mathbb Q)\ \cong\ \mathbb Z\oplus(\mathbb Z/2)^2
$$

except at $(q,d)=(8,-67),(12,-1)$, where the torsion is $\mathbb Z/2\oplus\mathbb Z/6$. On the **other six** the algebraic calculation here gives rank at most one. The earlier analytic rank-one certificates are separate inputs for existence on those six.

The 388 rows were selected by the previous 800-curve rank census. The proof of the generator statements below does not use that census to supply any rank, nor does it use BSD. The rows are counted by their original labels. No assertion of pairwise nonisomorphism or external priority is intended.

| Shape $q$ | Previously available points in the 350 | New points | Further points from the 800 | Full generators now | Still need coordinates |
|---|---:|---:|---:|---:|---|
| 8 | 43 | 8 | 2 | 53 | 46, 78, 79 |
| 11 | 41 | 1 | 3 | 45 | — |
| 12 | 47 | 0 | 4 | 51 | — |
| 13 | 32 | 3 | 3 | 38 | — |
| 17 | 31 | 7 | 6 | 44 | — |
| 18 | 38 | 3 | 5 | 46 | −67, 46 |
| 21 | 52 | 1 | 4 | 57 | — |
| 27 | 35 | 2 | 11 | 48 | −78 |
| **Total** | **319** | **25** | **38** | **382** | **6** |

The older register supplied 319 points saturated through 10,007. The argument below proves an absolute index bound and independently checks all necessary primes. It also applies to the 25 new points and the other 38 rank-one rows.

## Input and replay

Run the following command with Python 3.10 or later. No network, external arithmetic package or compiled search engine is needed.

~~~sh
python -B verify.py
~~~

The checker uses exact rational or integer arithmetic throughout. It verifies the model identities, rank upper bounds, point coordinates, torsion orders, index bounds and local certificates. It rejects a failed check with an exception even under optimized Python. The expected summary is 388 upper bounds, 28 nonzero pairings, 382 generators, 3,324 odd-prime exclusions and a largest a priori free index bound of 69. The remaining pairs are $(8,46),(8,78),(8,79),(18,-67),(18,46),(27,-78)$.

* **points.json** contains the 344 generators in the original 350-row register. The 25 new entries include a binary quartic and reconstruction data.
* **additional.json** contains 38 more generators. When the source has middle root $e_2\ne0$, the displayed coordinate is the source coordinate minus the recorded source shift.
* **pairings.json** contains one nonzero Cassels pairing for each of the 28 rank bounds needing it, with 214 local point records in all.
* **remaining.json** identifies the six coordinate deficits. The analytic metadata are preserved for orientation and are not checked by this program.

In the given model $y^2=\prod_i(x-e_i)$ the middle root is zero. To verify every label, start with roots $0,u,v$ from the table, multiply by signed squarefree $d$, sort, and subtract the middle root. Remove the largest square common to the nonzero roots on each side before comparing. Division of the roots by $g^2$ is accompanied by division of $x,y$ by $g^2,g^3$.

| $q$ | $u$ | $v$ |
|---:|---:|---:|
| 8 | 8576 | 252791 |
| 11 | 341 | 27125 |
| 12 | 351 | 1375 |
| 13 | 559 | 74304 |
| 17 | 1241 | 373760 |
| 18 | 258875 | 635579 |
| 21 | 10989 | 23680 |
| 27 | 54656 | 99125 |

## Finding the 25 additional points

The decisive choice was to search both sides of a rational 3-isogeny. **Twenty-three** of the new certificates use the 3-isogenous curve. The other two use the original model. Two searches also pass through a further quadratic covering. A dual isogeny carrying a generator to a generator scales its canonical height by three. This makes one direction particularly useful when it gives access to a shorter point. The saturation check below determines the actual index after transport.

Take the split search model $y^2=f(x)$ with roots $h_i$, and a nonzero rational order-three kernel abscissa $r$. The kernel is Galois stable even if its ordinates are not rational. The normalized quotient map has abscissa

$$
V(x)=x+\frac{2f'(r)}{x-r}+\frac{4f(r)}{(x-r)^2}.
$$

This is the sum of the two translated abscissa corrections in Vélu's formula. The kernel condition is $f'(r)^2=4f(r)(3r-\sum h_i)$. For the maps retained in these data, $V(h_i)-V(0)=9e_i$. Thus the target coordinates are $(V(x)-V(0))/9$ and $\pm yV'(x)/27$. The verifier checks these equalities and independently substitutes into both cubics.

For a candidate Kummer triple $D$, solve the conic

$$
D_i U^2-D_j V^2=(h_j-h_i)W^2.
$$

Parametrizing by lines through a rational point gives binary quadratics $U,V,W$. For the third index $k$, test whether $D_k(D_i U^2+(h_i-h_k)W^2)$ is a square. A rational change of parameters and removal of square content give the stored quartic. The checker verifies both homogeneous identities by evaluation at five distinct arguments and verifies the square at the recorded parameter. In the reducible case $C F G$ with quadratic factors, one can first impose $F=d_0 z^2$ and parametrize this second conic, leaving $C d_0 G$ to test. The two additional-cover records supply parameters and a pullback to the primary search. For this extra step the verifier checks the displayed specialization only. These are positive certificates. No completeness of a parameter search is used.

For $(8,21)$ the search roots are $(-11526144,0,1582875)$. The parameter $(830,81)$ gives

$$
x'=-722463381656000964/73598806681.
$$

Using $r=3001600$ gives a generator on $y^2=x(x+180096)(x-5128515)$ with abscissa

$$
x=-117911599130738864958353430537649725868356
    /1271175304033564463770404819692130961.
$$

The Kummer triple is $(231,-201,-5159)$. Both ordinates and the reduction primes are in the same row. For the two further-cover examples, $(8,-77)$ uses $(18235,1847)$ and $(17,61)$ uses $(-36619,4549)$.

## Algebraic rank upper bounds

Use the standard split 2-descent map given by the squareclasses of $x-e_i$, taking the derivative at the vanishing factor of a rational branch point. The three classes multiply to one. Outside the primes dividing $2\prod_{i<j}(e_i-e_j)$, negative valuations of $x$ are even, and at most one factor of an integral $x$ can vanish modulo the prime. Thus two independent global classes use only the sign and the indicated primes.

For each relevant place, the program spans the local image by the rational torsion classes and explicit local points. It accepts an abscissa precisely when the cubic is a nonzero local square, with torsion treated separately. At odd primes the valuation parity and the unit Legendre symbol determine the class. At two use valuation parity and the odd unit modulo eight. At infinity use the sign. The standard local group dimensions of $E(\mathbb Q_v)/2E(\mathbb Q_v)$ are respectively 2, 3 and 1 for these split cubics. Indeed the formal group contributes an extra index two at the dyadic place, the real curve has two components and the rational 2-torsion at all finite places has order four. Reaching those dimensions certifies that the local images are complete.

Reducing the columns of the global basis modulo those local images and taking binary nullity gives 360 Selmer dimensions of three and 28 of five. For each split cubic the torsion subgroup modulo twice itself has dimension two, equal to the dimension of its subgroup killed by two. Hence a Selmer dimension of three allows at most one free direction.

For each dimension-five row, the verifier exhibits two Selmer classes $c,d$ with nonzero Cassels pairing. For the cyclic indices $i,j,k$, it checks a rational point and constructs a primitive tangent $L_i$ on the conic

$$
c_j U_j^2-c_k U_k^2+(e_j-e_k)t^2=0.
$$

The local witnesses solve $c_i U_i^2=X-e_i t^2$. At infinity each square root is enclosed between rational endpoints and each tangent has certified sign. At a finite place let $k_0=v_p(Y_i)$ for the approximate root. The congruence is checked through exponent $N+k_0+v_p(c_i)+[p=2]$, with $N>k_0+[p=2]$. After dividing the congruence by $c_i$, apply Hensel's lemma to $Y^2-(X-e_i t^2)/c_i$ at $Y_i$. The residual valuation is at least $N+k_0+[p=2]$ and the derivative valuation is $k_0+[p=2]$. Thus there is an exact root congruent modulo $p^N$. Each tangent value has enough surplus digits to decide its squareclass. The sum of additive Hilbert symbols

$$
\sum_v\sum_i [L_i(P_v),d_i]_v
$$

equals one in $\mathbb F_2$ in every such row. At omitted odd places choose local points away from the finitely many tangent zeros and scale to primitive integral coordinates. Each projection to a conic remains primitive, since simultaneous vanishing of any three coordinates in the residue field would force the fourth to vanish. The diagonal coefficients are units and each primitive tangent cuts twice its section on the smooth integral conic. Hence the tangent evaluation has even valuation. All $d_i$ are units, so the local Hilbert symbols contribute zero. By its alternation and vanishing on the rational Kummer image, one nonzero entry gives rank at least two and radical dimension at most three. This proves the same rank bound without a finiteness hypothesis on Sha.

## A uniform elementary height bound for this panel

For the height argument use the square-reduced model

$$
y^2=x(x-a)(x-b),\qquad a<0<b.
$$

Put $h(P)=\log\max(|X|,Z)$ for the primitive fraction $x=X/Z$, $Z>0$. Use $H(P)=\lim_{j\to\infty}4^{-j}h(2^jP)$, twice the common Néron–Tate convention. We use the standard quadraticity and torsion invariance of this height. The homogeneous duplication pair is

$$
A=(X^2-abZ^2)^2,\qquad B=4XZ(X-aZ)(X-bZ).
$$

Before removing the common factor, the maximum of their absolute values lies between $\max(|X|,Z)^4$ and $C\max(|X|,Z)^4$, where

$$
C=\max\{(1+|ab|)^2,4(1+|a|)(1+b)\}.
$$

The lower bound uses $-ab\ge1$. Iteration immediately gives $H(P)\le h(P)+\log(C)/3$.

**Odd primes.** The checker verifies squarefree $\gcd(a,b)$ and, at every odd prime dividing only one root difference, that its exponent $k$ divides six. In this latter case the reduction is multiplicative of type $I_{2k}$, since $c_4$ is a unit. At any odd prime dividing both $a,b$, the singularity is a cusp. The equation is minimal there. Indeed, if all differences have valuation one the discriminant valuation is six, and if one is higher then $v_p(c_4)=2$. These alternatives also cover $p=3$. The standard Kodaira–Néron component group has exponent dividing four or three in additive reduction and dividing $2k$ in the multiplicative case. Consequently **$12Q$ has nonsingular reduction at every odd prime** for every rational point $Q$. This remains true after any further doubling. On the smooth locus the duplication pair cannot have common odd content. A common zero modulo an odd prime requires a repeated root at the reduced abscissa, as follows directly from $A,B$.

**Two.** Sort the three valuations of $a,b,a-b$ as $u,u,w$ with $u<w$, verified row by row. Translate one endpoint of the closest pair to zero, so the two nonzero roots have valuations $u,w$. The input translation is unimodular. On the output it replaces $A$ by $A-tB$ for translation by $t$ and leaves $B$ unchanged, preserving the common divisor. For even $Z$ the translated numerator is odd. Otherwise, with $s=v_2(X)$ in the new chart, if $2s\ne u+w$ then $v_2(A)\le2(u+w)$. If $2s=u+w$ then $u<s<w$ and $v_2(B)=2+2s+u$. In all cases the common exponent is bounded by $D=2(u+w)+2$.

It follows by iteration that for any non-torsion $Q$,

$$
144 H(Q)=H(12Q)\ \ge\ h(12Q)-D\log(2)/3.
$$

The point $12Q$ is a real double and lies on the unbounded component, hence $x(12Q)\ge b$. For one reduced model $(-1728,0,22)$ the crude bound needs strengthening. At the good prime 17 there are exactly twelve points, so $12Q$ reduces to infinity. Its denominator is divisible by $17^2$, which contributes more than eight extra bits to the lower bound for $h(12Q)$.

Define $L=3\lfloor\log_2 b\rfloor-D$, adding 24 in that exceptional case. The checker finds $L>0$ throughout. Let $U$ be three times the bit length of $\max(|X|,Z)$ for the displayed point $P$, plus the bit length of $C$. For $P=mQ+T$ with torsion $T$ and $Q$ a generator of the free part,

$$
m^2=H(P)/H(Q)\ \le\ 144 U/L.
$$

Only integer bit lengths and integer square roots enter the resulting index bound.

## Full saturation

For each point row, point counts at the recorded odd good primes bound torsion by their gcd. Rational torsion injects at such primes over $\mathbb Q$ by torsion-freeness of the reduction kernel. Rational 2-torsion gives the lower bound four. In the two order-twelve cases the checker also exhibits a rational point of order three by the tangent criterion, with abscissae 1454436 and 576 respectively.

The displayed point's Kummer triple is different from each torsion triple, proving infinite order and odd free index. The odd-order torsion contributes trivially to this test. For each odd prime $\ell$ up to the row's index bound the certificate supplies a good prime $p$ where $N=\#E(\mathbb F_p)$ is divisible by $\ell$ times the rational torsion order and

$$
[N/\ell]\overline{P}\ne O.
$$

If $\ell$ divided the free index then $\overline P$ would be an $\ell$-multiple plus a rational torsion reduction. Both summands would be killed by $N/\ell$. Thus all possible prime factors are excluded, including three on the two order-twelve rows. This proves the generator assertion.

## Provenance and limits

The pre-existing coordinates were taken from the December 20 Crest–Root replay, specifically the rank register with points, the expanded census, and the corrected $(17,70)$ point. The local pairing data are a reduced selection from the archived pairing receipts, translated along with the roots. Their arithmetic is checked anew. The 25 new points were found by conic parametrization, reduction of binary quartics and a modular square sieve. Only positive witnesses are required for replay.

The theoretical inputs are standard split Kummer descent, the local index formula for multiplication by two, Cassels' pairing on the 2-Selmer group, the Kodaira–Néron reduction table, and the quadraticity of the canonical height. See J. W. S. Cassels, *Second descents for elliptic curves*, J. Reine Angew. Math. 494 (1998), 101–127, and J. H. Silverman, *The Arithmetic of Elliptic Curves* and *Advanced Topics in the Arithmetic of Elliptic Curves* for the elliptic-curve background. This is a computer-assisted argument with an exact checker. The general mathematical inputs are not formalized in a proof assistant.

No inference about generators is made for the six missing rows. No point on a higher-genus cover is inferred from these elliptic coordinates.
