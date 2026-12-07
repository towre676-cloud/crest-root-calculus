# A rational parameter for the real-quadratic frontier

The three residual nonrational paths for $(5,13,1)$ are one orbit under the rational branch symmetries. Choose the path whose ratios relative to the last linear form have classes $(5,5,1,5,5,1)$. The torsion trace on this path gives $v+\bar v=1$. Consequently a nonrational solution has
$$
 v=(1+\sqrt{13}\,t)/2,\qquad t=a/b\in\mathbb Q^\times,\qquad \gcd(a,b)=1,\quad b>0.
$$
The other paths are obtained by rotating this one. The homogeneous map $(A,B,W)\mapsto(A+B,2A-B,\sqrt{13}W)$ transports the result to $(3,13,-13)$. Its square on the abscissa coordinates is $3I$. [Reflection proof](REFLECTION-TRACES.md) · [Branch substitution](branch_isomorphisms.py).

**Necessary denominator.** Every such $t$ satisfies $8840\mid b$. For a direct proof put $\theta=(1+\sqrt{13})/2$ and $\theta^2=\theta+3$. Evaluate the integral forms at the pair $(b-a+2a\theta,2b)$, dividing both entries by 2 on the both-odd chart at 2. For the six rational class representatives $h_j$ above, each product $h_i h_j L_i L_j$ is a square in $K$. Its square root is integral locally since the product is integral. Hence it is a square modulo $q^n\mathcal O_K$ as well. The program enumerates every square in the finite ring and every primitive rational parameter in the affine chart $(a,1)$ and the chart $(1,b)$ with $q\mid b$. Rescaling a primitive parameter by a unit preserves the tests. One extra parameter digit at 2 justifies the exact division on its both-odd chart.

| $q$ | Ring modulus | Parameter modulus | Surviving cells, all in the chart $(1,b)$ |
|---:|---:|---:|---|
| 2 | 32 | 64 | $b\equiv0\pmod8$ |
| 5 | 25 | 25 | $b\equiv0\pmod5$ |
| 13 | 169 | 169 | $b\equiv0\pmod{13}$ |
| 17 | 289 | 289 | $b\equiv0\pmod{17}$ |

There is also a global squareclass restriction. Pairing forms $01$, $25$ and $34$ gives the three rational factors
$$
 13t^2-81,\quad 325t^2-9,\quad 208t^2-36
$$
up to the square factor 4. Within each pair the two prescribed classes agree. Each rational factor is therefore a square in $K$, so its rational squareclass belongs to $\{1,13\}$. All three have the same rational class since the norm of the ratio of any two forms is the norm of a rational representative times a square, hence a rational square. Conjugation exchanges the forms in each pair up to a minus sign. As $8\mid b$, the first numerator $13a^2-81b^2$ is $5\pmod8$. This forces class **13** for all three. In particular the rational-ordinate branch of this reflected sextic is excluded.

Writing $A(t)$ for the product of the three displayed factors, substitution gives $64 F_5(v,1)=A(t)$. The outstanding nonrational problem is contained in the rational points of the genus-two curve $y^2=13A(t)$, with the additional denominator, three squareclass and original path conditions above. PARI's bounded rational-point search finds no finite $t$ of naive height $\max(|a|,b)\le10^6$ on either $y^2=A(t)$ or $y^2=13A(t)$. The even-degree rational model at twist 13 has rational points at infinity, which are outside this finite parameter test. The bound leaves higher parameters open, as well as the separate rational-abscissa census obligation. [Exact local tables and bounded search](real_reflection.py).
