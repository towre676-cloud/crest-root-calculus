# All positive Pell iterates over the Crest–Root quintic

Let C be the smooth projective model of y² = x⁵ − x + 1. Write g(t) = t(t−5)(t−10) and M(t) = (t+2)/(t+1). For n ≥ 1 and nonzero rationals d,e, let Y(n,d,e) be the smooth projective normalization over C obtained by adjoining z,w with

    d z² = g(x),        e w² = g(Mⁿ(x)).

**Theorem 1.** Over both Q and Q(i), Y(1,1,1) has exactly four points, all above the infinity of C. For every n ≥ 2, Y(n,1,1) has no points over either field.

**Theorem 2.** For every fixed nonzero rational twist pair d,e the program determines all positive n and all occupied fibres over Q and Q(i). It reduces the entire orbit to finitely many quartic Thue equations. For a single supplied n direct fibre evaluation uses only integer and rational arithmetic.

## Run the solver

The single-index solver uses Python 3.9 or later. The all-index solver and full replay also use cypari2 with PARI. The published receipts used cypari2 2.2.4 and PARI 2.17.2. In an environment with PARI development files installed, use `python -m pip install cypari2`. A conda-forge environment with Python and cypari2 supplies both.

    python pell_fibres.py 1 --points
    python pell_fibres.py 2 --d 1 --e 714 --points
    python all_iterates.py --d 1 --e 714
    python all_iterates.py --d 1 --e -1 --field Qi
    python replay.py

Every completed all-index run prints JSON containing the excluded congruences, unconditional Thue job counts, and all occupied exponents with their fibres. For coordinates at an occupied exponent, use the single-index command with `--points` and the same field and twists. At infinity `limit_s3_z` means the value of s³z with s=x²/y. A pole marked ramified specifies a unique branch after the other square root has been chosen. An interrupted or failed run produces no completeness assertion. For larger jobs, the environment variable `PELL_PARI_STACK_MAX` sets the PARI stack ceiling in bytes.

[Use the Illustrated Edition calculator](https://crest-root-illustrated-edition.towre676.chatgpt.site/curve-machinery/pell/index.html)

## Arithmetic input from Crest–Root

The rational register EM77 in main commit 52d3b39f0fa222da2fd2f539e141d91946ddfc98 closes C(Q) with the ten affine points (−1,±1), (0,±1), (1,±1), (8,±181), (7/9,±173/243), and one point at infinity. The sharp reduced abscissa denominator is 9, and the absolute logarithmic abscissa height is at most log 9. In the rational branch with the larger Chabauty computation the archive records 70,657 classes, 70,646 immediate exclusions, six finite survivors and five flagged cases. Four flags are excluded at higher precision. The prior proof handles the remaining infinity case. The odd S-class certificate discharges the former generalized Riemann hypothesis assumption.

The separate Gaussian census adds exactly (i,±1) and (−i,±1). For this note the finite-certificate verifier from the archived Gaussian census was run, after matching its enclosing archive to the SHA-256 in main. It checked the primitive minor, the 62 character columns, disjointness of the two local signature lists from the possible global lifts, and the projective point list. The two rational Chabauty receipts were read and their counts checked. The underlying number-field and local-graph reconstructions are inherited from the project.

[EM77 status](https://github.com/towre676-cloud/crest-root-calculus/blob/52d3b39f0fa222da2fd2f539e141d91946ddfc98/research/reciprocal-pursuit/audit/imported-inputs/selmer/context/REGISTER-UPDATE.md) · [Rational proof and its arithmetic inputs](https://github.com/towre676-cloud/crest-root-calculus/blob/52d3b39f0fa222da2fd2f539e141d91946ddfc98/research/reciprocal-pursuit/audit/imported-inputs/selmer/context/Research.md) · [Gaussian audit, section 2](https://github.com/towre676-cloud/crest-root-calculus/blob/52d3b39f0fa222da2fd2f539e141d91946ddfc98/research/reciprocal-pursuit/audit/recovered-proof-audit.md) · [Finite-map transfer theorem](https://github.com/towre676-cloud/crest-root-calculus/blob/52d3b39f0fa222da2fd2f539e141d91946ddfc98/research/reciprocal-pursuit/reconciliation/gaussian-latest/general/TERMINATION.md)

## Proof of Theorem 1

Any rational or Gaussian point projects to the corresponding completed census on C. The first square test leaves exactly the three base abscissas 0,1,∞ over either field. The rejected rational abscissas give g(−1) = −66, g(8) = −48, and g(7/9) = 22078/729 with 22078 = 2·7·19·83. None is a square even over Q(i), where a rational number that has a square root is a rational square or its negative. At the additional Gaussian abscissas g(i) = 15+49i and g(−i) is its conjugate. Their norm 2626 lies strictly between 51² and 52². At x=0 the first cover ramifies. At x=1 its value is 36. At infinity g(x) has order −6 and square leading coefficient 1 in the parameter s=x²/y, so that this double cover has two rational branches.

Put (1+√2)ⁿ = Aₙ+Bₙ√2. Both Aₙ,Bₙ are positive, coprime, and Aₙ is odd. The Pell transformation is represented by the matrix with rows (Aₙ,2Bₙ) and (Bₙ,Aₙ), with determinant (−1)ⁿ. Consequently the candidates in the second test, already reduced, are

| base x | Mⁿ(x) | reduced denominator |
| --- | --- | --- |
| 0 | 2Bₙ/Aₙ | Aₙ |
| 1 | Aₙ₊₁/Bₙ₊₁ | Bₙ₊₁ |
| ∞ | Aₙ/Bₙ | Bₙ |

All three arguments are in [1,2], so g is positive. A positive rational is square in Q(i) exactly when it is square in Q. For a reduced fraction a/b, b>0, the fraction g(a/b) has denominator b³, since a, a−5b, a−10b are all coprime to b. Hence b must be a square. The square Pell numbers with positive index are B₁=1 and B₇=169. The only square Aₙ with positive index is A₁=1. Ribenboim uses Uₙ=Bₙ and Vₙ=2Aₙ. The corresponding results are §§2.3 and 2.7 of [P. Ribenboim, Pell numbers, squares and cubes, Publ. Math. Debrecen 54 (1999), 131–152](https://publi.math.unideb.hu/paper/1189/download/10_5486_PMD_1999_1987.pdf).

At x=0 only n=1 remains, and g(2)=48 fails. At x=1 the only remaining n is 6, giving 239/169. At x=∞ the remaining n are 1 and 7, giving 1 and 239/169. The prime 239 divides the reduced numerator of g(239/169) exactly once. This leaves only n=1 at infinity with g(1)=36. Each of the two branches of the first cover has two rational choices w=±6. More explicitly, the four normalized points are distinguished by (lim s³z,w)=(±1,±6) with independent signs.

The functions define a genuine degree-four cover for all n under consideration. The first elliptic projection has branch values 0,5,10,∞ on the x-line, and their images by Mⁿ lie in [1,2]. Thus its branch set and the inverse images of the second branch set are disjoint. The finite branch values are rational and none is a root of the quintic. On C the first square root has six branch points and the second has eight. They have independent geometric squareclasses and distinct ramification. Riemann–Hurwitz for the degree-four map to C gives 2g(Y)−2=4·2+14·2=36, so g(Y)=19. In particular these counts concern the three-equation curve over C.

## The finite Thue calculation

For a seed [h:k] in the rational census, the primitive projected coordinates are N=Aₙh+2Bₙk, D=Bₙh+Aₙk. All seeds have N,D>0 from the first step onwards, except x=−1 at n=1, which gives [1:0]. At the following step that seed gives [1:1]. In particular x=±i never passes the first square test for a rational twist d, since its norm is 2626/d², a nonsquare in Q. All the finite second arguments at the surviving seeds belong to [1,2]. The pole is evaluated separately.

Let S be the set of primes occurring to odd valuation in e. For a prime dividing D the valuation of g(N/D) is −3 ord(D). For an odd prime p dividing N outside {2,5}, the two factors N−5D and N−10D are units. Thus outside S every valuation of D is even, and outside S ∪ {2,5} every valuation of N is even. Over Q(i) the same conclusion follows because a rational number with a Gaussian square root is a rational square or its negative. Signs do not affect these valuation parities.

Write N=a u² and D=b v² with coprime squarefree positive a,b. Their prime supports lie in S ∪ {2,5} and S respectively. For c=h²−2k² ≠ 0 the norm equation becomes

    U⁴ − 2(ab)² v⁴ = (−1)ⁿ c a²,        U=a u.

This is a genuine irreducible quartic Thue equation. A root of X⁴−2(ab)² has 2-adic valuation (1+2 ord₂(ab))/4. Its reduced denominator is four, so every field containing the root over Q₂ has degree divisible by four. Hence the degree-four polynomial is irreducible. The right side is nonzero. Each congruence exclusion in a receipt exhausts fourth powers modulo its indicated modulus. For every other case PARI enumerates all integral solutions with unconditional initialization `thueinit(P,1)`. [PARI Thue solver](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Polynomials_and_power_series.html#thue)

Take absolute values, require U divisible by a, reconstruct N,D, enforce primitivity and check the original orbit and its parity. Starting after the first step the coordinates are nonnegative and nondecreasing, and their sum strictly increases. Exact iteration to a given N,D therefore terminates. At each candidate n the code retests both original square roots on the normalized curve. This last test removes the extra solutions permitted by reducing to the norm and its valuation parities. The entire procedure is finite for each supplied rational d,e. Runtime depends on the twist factorization and quartic fields.

For (d,e)=(1,714) the complete answer over each field is eight points at n=1 and four at n=2. For (1,−1), Q gives no point at any positive iterate, and Q(i) gives four at n=1. These statements are replayed from the equations by `replay.py`.

## A separate explicit cutoff

Write a seed abscissa as [h:k] with coprime integers, k≥0, taking [1:0] for infinity and k>0 otherwise. Put

    N = Aₙ h + 2 Bₙ k,      D = Bₙ h + Aₙ k.

These are coprime. Multiplication in Z[√2] gives the exact norm equation

    N² − 2D² = (−1)ⁿ c,        c = h² − 2k².

Each seed from the rational census satisfies 0 < |c| ≤ 113 and h+k√2 > 1/3. The pole D=0 occurs only for h/k=−1 and n=1. Indeed all other seeds have nonnegative coordinates, and Aₙ/Bₙ=1 only for n=1 by the norm identity.

Write e=r/s in lowest terms, s>0, and put T=|r|s. For D≠0, if w is rational, the squarefree part q of |D| divides T. For a prime divisor of D the valuation of g(N/D) is −3 ord(D), and its parity must agree with the valuation of e. If the value is zero then |D|=1. Hence |D|=q v² for an integer v and q≤T. Thus the only possible iterates come from integral points on the finitely many quartics

    N² = 2 q² v⁴ + c     or     N² = 2 q² v⁴ − c.

Each quartic has four distinct complex roots since c≠0. This is where the construction gains an effective bound. It produces integral coordinates from the Pell norm and the square of the reduced denominator.

For an explicit uniform bound put H=max(113,2T²) and L=16^54272 H^12800. Theorem 2.2 of Bérczes, Evertse and Győry bounds log max(1,|v|,|N|) by L. Here the base field is Q, the set of places consists of the single archimedean place, the polynomial has degree four and coefficient height at most log H, and the multiplier is 1. In the authors’ formula the exponents specialize to 212·4⁴=54272 and 50·4⁴=12800. [Effective results for hyper- and superelliptic equations over number fields, Theorem 2.2](https://publi.math.unideb.hu/paper/1797/download/10_5486_PMD_2013_5748.pdf).

Now |D|≤T exp(2L) and (h+k√2)(1+√2)ⁿ=N+D√2. Hence 2ⁿ < 3(1+2T)exp(2L). Using log 2>1/2 gives the integral cutoff

    n ≤ 4L + 6(1+2T).

This bound includes the exceptional pole at n=1. It controls all rational twists in the first equation for the chosen e, since it used only the second equation and the exact base list. It is too large to serve as a practical enumeration strategy. Theorem 1 supplies the sharp cutoff 1 for the untwisted problem.

## Running the verifier

With Python 3.9 or later, run the following.

    python pell_fibres.py --check
    python pell_fibres.py 1 --d 1 --e 714
    python pell_fibres.py --cutoff --e 714

The first command tests the boundary fibres, the finite exceptional Pell values, the norm identities for all six seeds, and 128 initial iterates. The proof covers every positive iterate by the cited square classifications. The second command returns each rational fibre count for the specified twist and exponent. The third returns the exact integer cutoff in factored form.

At a smooth rational base point, write both functions as a local parameter raised to its order times a unit. If both orders are even there are four rational branches exactly when both leading units are squares, and otherwise zero. If exactly one order is odd, there are two rational branches exactly when the unit from the even-order equation is square. If both orders are odd, the corresponding test is whether their leading-unit ratio is square. These rules follow by separating the ramified quadratic factor from the unramified unit factors in the local field. They also handle poles. The supplementary code computes the rational census for fixed inputs using these rules, and takes the archived census and the cited number-theoretic theorems as mathematical inputs.

General effective Mordell still requires effective coverage of an arbitrary input curve and number field. Here the certified target C and the fixed Pell norm provide that coverage only for the stated family.
