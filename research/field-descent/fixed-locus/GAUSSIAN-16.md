# Two torsion traces determine the Gaussian shape-16 abscissa

**Theorem.** The normalized target $(s,d,c)=(16,-1,-1)$ has 18 projective points over $K=\mathbb Q(i)$. In the quintic coordinate $x=1/(v-16)$ its finite fibres are as follows.

| Abscissa $x$ | Ordinates |
|---|---|
| $-1/31,-15/224,-15/241,-16/241,-16/255$ | $0$ |
| $-1/14$ | $\pm527/196$ |
| $-1/15$ | $\pm16i/225$ |
| $-1/16$ | $\pm15i/256$ |
| $-1/17$ | $\pm434/289$ |
| $-2/31$ | $\pm238/961$ |
| $0$ | $\pm240i$ |

The odd-degree model has one further point at infinity. The table gives seed 126. The original quintic for seed 103 is its negative, so multiplying all listed ordinates by $i$ gives the seed-103 fibres. [Both original-model lists](source_lists.json).

### The remaining three paths

Number the linear forms from zero in the order $v-16, v+15,16v-1,15v-16,15v+1,16v-15$. Write $\ell_j$ for these forms. The canonical quadratic descent yields 90 squareclass paths. Its prior torsion and rational-twist certificates leave nine paths; the split place at $i\equiv23\pmod {53}$ removes six. The verifier recomputes this place by two projective enumerations, and recomputes the 90 global paths by the original and independent enumerations.

For each of the three remaining paths, all $\operatorname{Norm}_{K/\mathbb Q}(\ell_j/\ell_5)$ have rational square class one. The two products of four forms with indices $I=(0,1,2,5)$ and $J=(1,3,4,5)$ both have square class one in $K$. These statements concern the squareclasses prescribed by the paths. The program proves them by testing the exact basis products, independently of their enumeration order.

Suppose a remaining point has nonrational abscissa $v$. Write a chosen quartet as $a v+b, u_jv+t_j$ and put $d_j=at_j-bu_j$, $L=a\prod_j d_j$. A square root $Z$ of the four-form product in $K$ gives
$$
 X=\frac L{a v+b},\qquad Y=\frac{La^2Z}{(av+b)^2},\qquad
 Y^2=\prod_j(X+Lu_j/d_j).
$$
For $J$ apply the $K$-isomorphism $(X,Y)\mapsto(-X,iY)$, negating the three roots. In both rows below, $X$ records the abscissa after this choice.

| Quartet | $X$ | Cubic roots | $x(2G)$ for $G$ of order four |
|---|---|---|---:|
| $I$ | $1905105/(v-16)$ | $-61455,-119536,-126480$ | $-61455$ |
| $J$ | $13765920/(v+15)$ | $856800,921825,863744$ | $921825$ |

Both rational curves have the same global minimal Weierstrass coefficients $[0,1,0,-1274978720,-16780587813900]$. PARI's elliptic descent returns lower and upper rank bounds $[0,0]$. Its rational torsion group has invariant factors $4,2$. On the displayed models, generators of order four are respectively $(-122910,860370)$ and $(860370,860370)$.

### The rational trace determines two equations

Let $P$ denote the point on a displayed elliptic curve and let $\bar P$ be its Gaussian conjugate. The degree-one rational map $v\mapsto X$ gives distinct abscissae for $P$ and $\bar P$. Their chord is therefore nonvertical and defined over $\mathbb Q$. Its third intersection is $-T$, where $T=P+\bar P$ is a finite rational torsion point.

For each cubic root $e$, $X-e$ is a nonzero rational constant times one of the ratios $\ell_j/(av+b)$. Hence $\operatorname{Norm}(X-e)$ is a nonzero rational square. If the chord has equation $y=H(x)$, evaluation of the cubic minus $H(x)^2$ at $e$ gives
$$
 H(e)^2=\operatorname{Norm}(X-e)\,(x(T)-e).
$$
In particular $x(T)-e$ must be a rational square whenever $e\ne x(T)$. Enumerating the seven nonidentity rational torsion points on either curve leaves just $T=(h,0)=2G$, displayed in the last column of the table. Equivalently, the split two-descent class of the trace is trivial and $2E(\mathbb Q)$ has one nonzero element. The enumeration checks the square condition directly.

Set $\Delta=\prod_{e\ne h}(h-e)$. The addition law at $(h,0)$ gives $(X-h)(\bar X-h)=\Delta$. The denominator $av+b$ is nonzero at a nonrational $v$, and $X=h$ would also force $v$ rational. Clearing denominators on the two models gives, respectively,
$$
 117078227775(v+\bar v-1)=0,\qquad
 845984613600(v\bar v-1)=0.
$$
Thus $v,\bar v$ are the two roots of $z^2-z+1$, of discriminant $-3$. Its splitting field is $\mathbb Q(\sqrt{-3})$, so neither root belongs to $\mathbb Q(i)$. This excludes the three paths for nonrational abscissae over the whole field, including the rotation-fixed residue discs at 19 and 31. It uses no good-reduction assumption at 31.

For a rational abscissa, a rational value that is a square in $\mathbb Q(i)$ is a square or the negative of a square over $\mathbb Q$. The two established rational lists at scales $-1$ and $1$ therefore exhaust these abscissae. The verifier recovers both lists, checks their union against the prior quadratic output, and extracts the ordinates exactly in $K$.

From this directory run `python gaussian16_trace.py` with assertions enabled, Python, cypari2/PARI and SymPy. The program prints the two factored identities and the exact normalized point list. [Executable proof](gaussian16_trace.py)

The independently implemented pencil-of-lines calculation uses three four-form projections common to all three paths. It keeps all finite rational torsion labels. The possible trace and norm pairs have discriminants drawn from $-3,145/209,289/225,30305/256,65025/256$. None is the negative of a nonzero rational square. [Independent PARI verifier](gaussian16_pencil.py).
