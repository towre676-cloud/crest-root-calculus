# Four-form quotient twists on the surviving rational paths

The seed-2 auxiliary curve is the twist by $915$ of
$E_0:y^2=x(x-81)(x-3721)$, with $81=9^2$ and $3721=61^2$. In the split-root convention the twist by $d$ has roots $(0,81d,3721d)$. Over $\mathbb Q(\sqrt d)$ the isomorphism from the base cubic sends $(x,y)$ to $(dx,d\sqrt d\,y)$.

## A formula valid on every shape

Use the four forms with zero-based indices $(0,1,2,4)$ in the order of the seed-2 proof. Write $h$ for the rational squareclass of their product. For the anchor $av+b=(s-1)v+1$, the other three determinants $at_j-bu_j$ are $-(s^2-s+1),\ s(s-2),\ -(2s-1)$. In the quotient cubic with roots $e_j=-Lu_j/(at_j-bu_j)$, where $L=ah\prod_j(at_j-bu_j)$, translation by the second root gives

$$
(e_0-e_1,0,e_2-e_1)
=h(s-1)^2\big((2s-1)^2,0,(s^2-s+1)^2\big).
$$

Put $g=\gcd(2s-1,s^2-s+1)=\gcd(2s-1,3)$, using $4(s^2-s+1)=(2s-1)^2+3$. Rescale the abscissa by $((s-1)g)^2$ and the ordinate by $((s-1)g)^3$. The resulting model has roots $(0,hm^2,hn^2)$ with $m=(2s-1)/g$ and $n=(s^2-s+1)/g$. This gives $(m,n)=(9,61)$ at $s=14$.

## A second rank-zero certificate on the seed-2 orbit

The six scale-39 paths on shape 14 form the single symmetry orbit proved in [the seed-2 note](RATIONAL-14.md). On its representative $(0,83,64,104,95,0)$ the following three choices produce twists of precisely $E_0$, after a rational translation and square rescaling of the abscissa.

| Forms | Twist | Conductor | Certified rank |
|---|---:|---:|---:|
| $(0,1,2,4)$ | $915$ | 1,218,999,600 | 0 |
| $(0,1,3,5)$ | $-910$ | 2,424,676,800 | 2 |
| $(2,3,4,5)$ | $33306$ | 88,743,170,880 | 0 |

Every one of these six paths has a quotient for each of the three twists. One base table of 850,000 coefficients gives strict enclosures

$$
3.50611<L(E_{915},1)<3.50612,\qquad
4.6459<L(E_{33306},1)<4.6522.
$$

At $d=33306$ the partial sum is $4.6490586258780\ldots$ and the absolute tail is below $0.003104$. The root number is $+1$ in both central-value computations. Modularity and the analytic-rank-zero theorem give rank zero over $\mathbb Q$. For $d=33306$ the reduction orders at the good primes 11 and 17 are 8 and 20. Their gcd is four, attained by the rational two-torsion. Hence this second four-form quotient also excludes every nonbranch point on its path. It yields another proof for the existing six-point seed-2 list. At $d=-910$ PARI two-descent gives equal rational rank bounds of two.

## Reusing Fourier coefficients exactly

For a squarefree signed twist $d$, take its fundamental discriminant $D$ and its Kronecker character $\chi_D$. Away from primes dividing $D$, the twist is unramified and tensors Frobenius on inertia invariants with the scalar $\chi_D(p)$. The local Euler polynomial therefore undergoes the substitution $T\mapsto\chi_D(p)T$, including at bad unramified primes. Multiplicativity gives $a_m(E_d)=\chi_D(m)a_m(E_0)$ when $\gcd(m,D)=1$. At each $p\mid D$, compute the actual twisted local coefficient and conductor exponent. At good reduction use the degree-two Euler recurrence, and at bad reduction use $a_{p^k}=a_p^k$. Combine with the prime-to-$D$ coefficients multiplicatively. This procedure allows ramification to change the reduction type and the local Euler factor.

The verifier generates one base table per family, reconstructs all twists from it and compares the first 1,024 coefficients on every one of 89 models with direct PARI computations. For the two rank-zero seed-2 twists, it applies the explicit tail bound $4r^{M+1}/(1-r)$ with $r=\exp(-2\pi/\sqrt N)$ and sums by Arb ball arithmetic. Each twist uses its own conductor and root number.

## What this achieves on the open frontier

The 1,029-row checkpoint has six unresolved rational twist computations. These are shapes $3,6,8,10,17$ at scale $-13$ and shape $5$ at scale $13$. On each, the rational four-form search has six surviving paths. The verifier maps the $S_3$ orbit of a single nonbranch witness onto all six path masks, using exact rational substitutions. The respective initial abscissae are $19/53$ for shape 3, $5/29$ for shape 5, $2/5$ for shape 6, $4/11$ for shape 8, $5/11$ for shape 10, and $8/19$ for shape 17.

The rational witnesses give two direct tests for proposed height bounds on full discs. On shape 6 the six images of $2/5$ occupy the two order-three residue discs $8,12$ at good inert 19, three distinct rational abscissae in each. On shape 8 the six images of $4/11$ occupy the discs $6,26$ at good inert 31 with the same multiplicities. If a height map is injective on the full invariant chart, then its compatible exact right-hand sides on such a chart number at least three, since these rational inputs all have $Y^2=0$ and distinct $X$. A capacity argument for nonrational points can subtract occupied solutions or use strata excluding the rational axis. At both of these targets the quadratic nonrational step was already complete; the census obligation is precisely on that rational axis.

The $36\cdot15=540$ path and four-form choices give **74 distinct rational elliptic models in 20 base twist families**. To normalize roots $a<b<c$, remove the translation and common gcd of $b-a,c-b$, choose the smaller gap first, and retain the signed squarefree twist. Reflection of the ordered roots reverses the twist sign. A pointed isomorphism of split cubics acts on their three finite root abscissae by an affine map. Ordering those three roots determines the orientation up to reversal, and a rational change of Weierstrass variables requires square abscissa scaling. Thus the normalized parameters classify the models in this inventory. No symmetric arithmetic progression occurs. The open shape-3 and shape-5 stages give exactly the same 14 models. The other four shapes contribute 15 each in disjoint families. The primitive seed-2 family $(0,81,3721)$ occurs only in the seed-2 control.

PARI two-descent on the 74 open rational quotient models gives matching upper and lower rank bounds in every case. **43 have rank one and 31 have rank two.** Thus this specific four-form rank-zero strategy is exhausted on those 36 rational paths. The 43 rank-one models identify arithmetic input for further simultaneous Mordell–Weil calculations. This enumeration covers the rational twist obligations at the pinned checkpoint. Nonrational abscissae on the quadratic-field covers are a separate part of the census.

Run `python twist_families.py` in the fixed-locus directory, with assertions enabled, Python, cypari2, python-flint and the archived rational-cover verifier. The optional `--research` argument selects a different copy of the repository's research directory.
