# A seeded curve generator over the rationals

Version 1 generates smooth genus-nine covers with a complete point certificate and blind hyperelliptic inputs of genera 2 through 5. The seed, mode, genus, and version reproduce a draw. A separate entry point takes an expanded equation without its seed and computes its result.

```sh
node cli.mjs generate 4543 pell
node cli.mjs generate 4543 blind 3
node cli.mjs solve examples/seed-4543.json
node replay.mjs
python -m pip install sympy cypari2
python thue_replay.py examples/seed-4543.json
```

The command-line generator and direct solver require Node 18 or later and use no third-party packages. The optional independent arithmetic replay uses PARI/GP through cypari2 and SymPy. JSON coefficients are in ascending powers. A point array gives [x,y,z] on the cover or [x,y] on a hyperelliptic model. Infinity is counted separately.

## The draw

Start with the unsigned 32-bit seed. Add 0x9e3779b9 to the state at each step, wrapping modulo 2³². Apply the MurmurHash3 32-bit finalizer with right shifts 16,13,16 and multiplication constants 0x85ebca6b and 0xc2b2ae35. This permutes the words of the full-period additive sequence. An interval of width n uses words below 2³² − (2³² mod n), reduced modulo n. This discards the remainder that causes simple modulo bias. Successive draws are deterministic and correlated. This is a reproducible test corpus with possible duplicate and isomorphic curves. The finite coefficient boxes and 32-bit seed space give no uniformity on moduli.

The Pell draw selects b from 1 through 6, s from the odd integers −9 through 9, a from −20 through 20, and d from [−30,−15,−10,−7,−6,−5,−3,−2,−1,1,2,3,5,6,7,10,15,30], in that order. Acceptance is independent of the point count. The blind draw samples all nonleading coefficients of a monic polynomial from −8 through 8 in ascending degree. An exact polynomial gcd with its derivative rejects repeated roots and consumes the next coefficients from the same stream. Its odd degree gives one rational point at infinity. Enumeration visits each reduced x=N/D with D>0 and max(|N|,D)≤12 and performs an exact integer square test.

## A certificate from the equation

Write G=x²−2 and P=bG+sx+a. The smooth projective model of the cover is given by

    y² = H(x) = P(x)⁴ + 4G(x)⁴
    d z² = x(x−5)(x−10).

From H alone subtract 4G⁴, recover the positive-leading quadratic fourth root P, and verify all nine coefficients. The generator metadata and any list of previously solved curves play no role.

The projection t=P/G, v=y/G² maps the cover to v²=t⁴+4. If t is finite and nonzero, the rational right triangle with legs t² and 2 has square area t². Fermat's square-area theorem excludes it. Thus t=0, with v=±2. The two geometric poles of G are irrational. At infinity the leading coefficient b⁴+4 would have to be a rational square, excluded by the same theorem since b>0. This proves P(x)=0 at every rational point. Solve this quadratic and lift through both square equations with exact rational arithmetic. A zero square root contributes one lift. Distinct signs of a nonzero root contribute two. Every primitive denominator D divides b by the rational root theorem. If j=a−2b is nonzero, every nonzero numerator also divides j. If j=0 the only possible abscissae are 0 and −s/b. These statements yield a computable height bound directly.

For completeness, Fermat's descent starts with a primitive integer right triangle of square area with least hypotenuse. Clearing denominators and removing a common factor preserves square area. Its legs are 2mn and m²−n², with m>n coprime of opposite parity. The factors m,n,m−n,m+n in the area are pairwise coprime positive integers, hence squares. Write m=u², n=v², m+n=w², m−n=z². The positive integers h=(w+z)/2 and k=(w−z)/2 are coprime of opposite parity. Since 2hk=v², the odd one is e² and the even one is 2f². Then e⁴+4f⁴=h²+k²=m=u². The legs e² and 2f² now give square area and hypotenuse u smaller than the original m²+n², a contradiction.

## Transfer to modified Pell and quartic Thue equations

More generally, suppose an auxiliary quotient forces L·t to be integral for every finite rational projected value of t=b+(sx+a)/(x²−2), with positive integer L. For a reduced x=N/D write Δ=N²−2D². It is nonzero and coprime to D. From L·t integral obtain Δ | L(sN+aD). Multiply by aD−sN and use N²≡2D² modulo Δ. Cancelling D² gives

    Δ | L(a²−2s²).

This formula accepts a common denominator multiple L from any independently certified auxiliary constraint. In this family L=1. The square equation for z implies the squarefree part of |N| is supported on primes dividing 10d, and the squarefree part of D on primes dividing d, away from the separately tested x=0,5,10. Indeed, at p|D, the valuation of the cubic is −3v_p(D). At p|N outside 10d the other factors are units. The sign of N is unrestricted. Consequently |N|=Au² and D=Bv² with positive squarefree A,B in the indicated supports. For each signed divisor c of |a²−2s²| the finite Thue job is

    U⁴ − 2(AB)² v⁴ = cA²,   U=A u.

The coefficient 2(AB)² has odd 2-adic valuation, and the pure quartic is irreducible over Q (a positive nonsquare radicand). After exact congruence exclusions, the independent replay invokes PARI thueinit with flag 1, filters primitive solutions, tries both signs for N, and substitutes into the two original equations. It also checks the branch abscissae and infinity. It uses no rational roots of P as input.

## Smoothness and genus

Above the algebraic closure the eight roots of H come from P−rG for r=±1±i. Distinct factors share no zero since G and P are coprime (a²−2s²≠0). For each r the discriminant of P−rG is s²−4(b−r)(a−2b+2r), congruent to 1 modulo 4 in the Gaussian integers. Each factor has two distinct roots. At each real branch point 0,5,10 of the second square equation, H is positive. Infinity is unramified in the degree-eight model and ramified in the cubic. The disjoint branch sets of sizes 8 and 4 make the two quadratic extensions independent. Their degree-four compositum has two points of ramification index 2 at each of 12 geometric branch values. Riemann–Hurwitz gives 2g−2=−8+24=16, hence g=9.

## The featured seed

Seed 4543 was selected after generation to illustrate a nonintegral fibre. It yields P=2x²+5x and d=−6. The global norm divides 34 and the denominator divides 2. At x=−5/2 there are the four independent signs y=±289/8, z=±25/4. At x=0 there are two points y=±8, z=0. There are no rational points at infinity. The independent replay eliminates 122 coefficient/level triples by congruences and solves the other 22 Thue jobs. Across the full 144 jobs, direct substitution and the branch checks return these same six points. Seed 0 gives an empty rational locus. The examples include both outcomes and their replays.

The genus-nine proof works for every draw in its specified family over Q. The blind controls test how a method behaves when the auxiliary map has not been built in. Producing a successful certificate for an arbitrary smooth curve of genus at least two over an arbitrary number field remains the general effective Mordell problem.
