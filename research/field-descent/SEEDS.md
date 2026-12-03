# The two remaining rational curves

The seeded menu now has 96 full rational point lists. Seed 8 has 24 projective points and seed 103 has 12. The maximum finite abscissa heights are 529 and 255 respectively, where H(a/b)=max(|a|,b) in lowest terms. These bounds follow from complete lists. Both arguments control every denominator. The seed-103 argument below is a new proof submitted for independent review.

## The common reduction

Coefficients of y²=f(x) are in ascending order. Put t=(Lx−o)/m, where L is the leading coefficient. The new equation up to squares is y′²=m∏(t−bⱼ).

| Seed | f | o | m | b |
|---|---|---:|---:|---|
| 8 | 144,3024,24587,97258,187811,141960 | −53235 | 13 | 0,735,1183,1575,2535 |
| 103 | 57600,5356800,193708079,3430092898,29886621839,102845188320 | −6886954575 | 241 | 0,245055,1800511,2015775,14810655 |

Set aside the five finite branch points and infinity. For each other point write t−bⱼ=Dⱼ zⱼ² with signed squarefree Dⱼ. The prime support and exhaustive local tests are proved in README.md. The independent verifier uses integral residue disks, determines a last unknown class by the product, and treats negative valuations separately. It checks the support primes and all primes through 97. This gives 15 possible tuples for seed 8 and nine for seed 103. The rank-zero witnesses in rational-lists/8_1.json and 103_1.json settle nine and three tuples, respectively. Enumerating torsion on the indicated cubic, pulling back and testing the original equation gives three nonbranch abscissae in each case, 0, −1/(s−1), −1/s with s=4 or 16.

On v=s+1/x, w=(v−s)³y, the maps (1−v,w) and (1/(1−v),−w/(1−v)³) preserve the sextic and extend to automorphisms. In the t coordinate, for a map (at+b)/(ct+d), the j-th new class is the class of ((a−bⱼc)t+(b−bⱼd))(ct+d). Each factor is constant or a constant times a branch form. This gives a permutation without sampling. For each seed the six remaining tuples form one orbit. The poles occur only at branch values. The verifier checks the polynomial identities and computes the entire orbit.

## Seed 103 · a contradiction in the first nonzero digit

Take D=(255,−241,−31,−110670,−14). Suppose a nonbranch point exists. Write t=245055 S, S=R², since 245055=255·31². Multiplying the square conditions at indices 1,3,4, counting from zero, gives

    Z²=B(S)=3569367855−4062349261 S+500161037 S²−7179631 S³.
    62489025² B(S)=−1905105 ∏_{j=1,3,4}(245055 S−bⱼ).

At 11 a negative valuation of t would make all five factors have the same square class, impossible for D. Testing all residues with Dⱼ(t−bⱼ) square or zero leaves only 8, the residue of 245055. Hence S≡1 and R≡±1. Since B(1)=0 and B′(1) is a unit, k=ord₁₁ Z≥1 is finite and ord₁₁(S−1)=2k.

Write a₀ and a₆ for the constant and cubic coefficients of B. The two projections Pᵢ=(Xᵢ,Yᵢ) are

    X₁=(a₆ S−r₁)/16,    Y₁=a₆ Z/64,         r₁=−166720351,
    X₂=(a₀/S−r₂)/16,    Y₂=a₀ Z/(64 R³),    r₂=1354116415.

For the coefficient list (a,b,c,d) of B and then its reversal, the minimal equation is Y²=F(X) with F(X)=[U³+cU²+dbU+d²a]/4096 and U=16X+rᵢ. The checker constructs both equations and verifies minimality, rank interval [1,1] by PARI two-descent and the infinite order of the displayed witnesses in digit103.py. The only bad primes are 2,3,5,7,17,31,241. Every Tamagawa number divides four. Thus Wᵢ=4Pᵢ and Hᵢ=MᵢGᵢ, Mᵢ=#Eᵢ(𝔽₁₁)=12,16, are nonsingular at all primes. Both reduce to the identity at 11. Indeed Pᵢ reduces to (Tᵢ,0) with Tᵢ=Xᵢ(1), and Yᵢ≠0 ensures 2Pᵢ is nonzero. The formal group at 11 is torsion-free.

### Rank-one numerator lemma

Let E/Q be a minimal integral model y²=F(x)=x³+ax²+bx+c, good at 11 and of rank one. For a nonzero point Q with nonsingular reduction everywhere and reduction O at 11 put

    l(Q)=−ord₁₁(x(Q))/2,   D(Q)=log₁₁(num(x(Q))).

Use the 11-adic logarithm vanishing on roots of unity, and the numerator in lowest terms. Sign is immaterial. If H is such a point with l(H)=1, then for every such W of depth k,

    D(W) ∈ 11^(2k−1) ℤ₁₁,
    D(W)/11^(2k−1) ≡ (D(H)/11) · (121 x(H)) · (1/x(W))/11^(2k)  (mod 11).

**Proof.** Let Kₙ=(Φₙ,Ψₙ) be the homogeneous degree n² pair for x([n]Q), normalized at (1,0) to (1,0). By the division polynomial formulas Ψₙ(X,1) has leading term n² X^(n²−1) and Φₙ is monic with zero coefficient at X^(n²−1). For the latter assertion first use the short model, where weighted homogeneity gives no term of weight two, then translate x to x+a/3. The first-order term from translation cancels (a/3)Ψₙ. This also proves 11-integrality of these coefficients and the whole pair. The normalized pairs commute exactly by coprimality and their value at infinity.

Here is why reducing the output to lowest terms introduces no factors. For a prime q let eₙ(Q) be the smaller q-valuation of the two outputs on a primitive integer pair for x(Q). For fixed n these values are bounded above and below by compactness on primitive q-adic pairs, since the two forms have no common projective zero in characteristic zero. The duplication pair is

    K₂(X,Y)=((X²−bY²)²−4c(2X+aY)Y³, 4Y(X³+aX²Y+bXY²+cY³)).

It is primitive at every smooth reduction. At infinity this is immediate, and at a finite point the numerator is F′²−4(2X+a)F for Y=1. If 2y vanishes modulo q, smoothness forces F′ to be a unit, including at q=2. Every multiple stays in the subgroup of nonsingular reduction. Commuting K₂ with Kₙ therefore gives eₙ(2Q)=4eₙ(Q). Iteration and boundedness force eₙ(Q)=0. This holds at every q.

Consequently D(nQ)−n²D(Q) belongs to 11^(4l) ℤ₁₁ for l=l(Q), by evaluating Φₙ(1,1/x(Q)). With z=−x/y, the formal logarithm is z modulo 11^(l+1) and 1/x=z²+O(z³). Thus l(nQ)=l+ord₁₁(n), and the leading unit of 1/x scales by the square of the unit part of n. For n prime to 11 the displayed error is already divisible by 11^(2l). Applying multiplication by 11 one step at a time improves the congruence to

    D(nQ) ≡ n²D(Q) mod 11^(2l(nQ)),

because 4l≥2l+2 and any preceding error gains two powers. Rank one gives positive integers n,m with nW=±mH after killing torsion. At their common depth j we have ord₁₁(n)=j−k and ord₁₁(m)=j−1. Dividing the congruences for D by 11^(2(j−k)) gives divisibility and then the leading digit. Comparing 1/x at depth j eliminates the two unit parts and gives exactly the formula above. This uses no saturation hypothesis.

### Two evaluations of the same numerator ratio

First evaluate the lemma. For Hᵢ=MᵢGᵢ the depths are both one. Compute the digit of the logarithm of a unit N by (1−N¹⁰)/11 modulo 11, using N modulo 121. At Tᵢ the duplication numerator is Fᵢ′(Tᵢ)², a unit. Doubling Pᵢ gives reciprocal abscissa with leading term 4Yᵢ²/Fᵢ′(Tᵢ)². Doubling again multiplies this term by four. Thus l(Wᵢ)=k and, writing dᵢ=a₆,a₀,

    D(Wᵢ)/11^(2k−1) ≡ Cᵢ (Z/11^k)² mod 11,
    Cᵢ=(D(Hᵢ)/11)(121 x(Hᵢ)) 16dᵢ² / (4⁶ Fᵢ′(Tᵢ)²) mod 11.

| i | Tᵢ | Fᵢ′(Tᵢ) mod 11 | D(Hᵢ)/11 mod 11 | 121 x(Hᵢ) mod 11 | Cᵢ |
|---|---:|---:|---:|---:|---:|
| 1 | 9971295 | 10 | 1 | 1 | 3 |
| 2 | 138453215 | 3 | 3 | 1 | 9 |

Now write R=A/B₀ in lowest terms. Apply K₂ twice to (a₆A²−r₁B₀²,16B₀²) and (a₀B₀²−r₂A²,16A²) on their respective curves, without intermediate cancellation. Write Nᵢ for the first output and gᵢ for the positive gcd of the pair. Outside the seven primes the initial pairs are primitive by their determinants, and duplication preserves primitivity by good reduction. At the seven primes the full local partition gives the following valuations.

| q | ord g₁ | ord g₂ | maximum depth | retained disks | excluded disks |
|---|---:|---:|---:|---:|---:|
| 2 | 80 | 80 | 5 | 2 | 8 |
| 3 | 8 | 16 | 2 | 4 | 4 |
| 5 | 8 | 16 | 2 | 4 | 10 |
| 7 | 16 | 16 | 3 | 4 | 28 |
| 17 | 8 | 16 | 2 | 10 | 40 |
| 31 | 24 | 0 | 1 | 16 | 16 |
| 241 | 16 | 32 | 2 | 242 | 480 |

For reproducibility use (z,1) on ℤq and (1,z) on qℤq, up to a common unit. On a disk substitute z=c+qⁿu into each polynomial. The minimum valuation of the nonconstant coefficients bounds the error from the constant term. Discard a disk only if some Dⱼ(245055 A²−bⱼB₀²) is forced nonsquare by parity or unit residue, using the known unit bits up to modulus 8 at 2. Otherwise accept a pair's valuation only when the minimum constant valuation is strictly below both errors. Subdivide undecided disks into all q children. The table covers both charts.

These gcds equal |Nᵢ(1,1)|, since the second outputs vanish there and the check verifies the integers directly. Each Nᵢ has degree 32 in A,B₀ and depends only on their squares. Since B₀ is an 11-adic unit and S≡1 modulo 11^(2k), both primitive numerators are congruent up to sign to B₀³² modulo 11^(2k). Therefore D(W₁)≡D(W₂) modulo 11^(2k). The two computed coefficients 3 and 9 disagree, and Z/11^k is a unit. This contradiction excludes every nonbranch point of the representative and hence all six tuples. The five finite roots, infinity and both signs above 0, −1/15, −1/16 give exactly 12 points.

## Seed 8 · intersecting two arithmetic images

For D=(15,130,2,15,5), the two maps are

    A   t=1575+960R²    Z²=−15435−31773R²+24168R⁴+23040R⁶
    B   t=15R²          Z²=−22607130+810446R²−8398R⁴+26R⁶.

The products of branch differences at indices (0,2,4) and (1,3,4), times their respective squarefree twists, equal these right sides times 480² and 225². Each source point in the tuple therefore lifts to both curves. All four elliptic factors have rank one. The supplied Bianchi–Padurariu quadratic Chabauty computations used p=17 and working precision 30. Their analytic coverage is an input to this replay. The verifier recomputes every projected residue from the saved R coordinates and compares with its stored t precision.

| Model | Ω size | Unrecognized | Integral projections | Exact t |
|---|---:|---:|---:|---|
| A | 54,675 | 232,394 | 232,394 | 2535, 5415 |
| B | 24,624 | 104,673 | 93,039 | 735, 2535, 5415 |

The two integral unknown sets first separate modulo 17⁹, below their minimum available precision of 17 digits. All A values are units. The other B values have valuation −2 or −4. The comparison retains the union of both exact lists, so a point recognized on only one side is protected. A finite nonbranch t has finite R on both sides. The first two exact values are branches. At t=5415 one obtains x=11/91 with y=±20976/637. Its six abscissae under the automorphisms are 11/91, −11/168, −124/361, −124/507, −135/416 and −135/529. Together with both signs at 0, −1/3, −1/4 and the six branch points, this gives 24.

## Reproduction and scope

Run from research/field-descent with Python, cypari2, NumPy and SymPy. Use the solver ZIP or first generate the records with replay.py as in README.md.

    python digit103.py
    python seed_closure.py
    python verify_transfers.py
    python verify.py

The second command consumes ball-audit.json as a recorded analytic input for seed 8. To replay the intersection from the original Crest-Root-Seed8-Closure packet run the command below and compare its output to ball-audit.json.

    python check_balls.py /path/to/Crest-Root-Seed8-Closure/work

For a fresh independent Sage computation use the following commands. This slower route calls the original upstream implementation. The present audit used the supplied runs, whose launcher called PARI in process and whose optional prefilter skipped zero values on both runs. The full upstream rerun is provided for replication.

    git clone https://github.com/bianchifrancesca/QC_bielliptic.git
    git -C QC_bielliptic checkout --detach 209117b1647f1114e10abb99c720bf911eb10e6f
    sage regenerate8.sage

The single-character argument in README.md transfers these lists to 11 further rows. For the twists of seeds 5 and 13 the identities are 2f₅=4f₈ and −3f₁₃=9f₈. The verifier recomputes both quotient identities, all character rank upper bounds, the split good reductions with gcd 16, and the actual fibres. Eight rows use seed 8 and five use seed 103, including their rational rows. At this stage 670 pairs remained. The subsequent multiple-character descent resolved 407 of the 463 two-character pairs and two of the 159 three-character pairs. All 48 four-character pairs remain open. A method producing bounded arithmetic images for arbitrary curves and fields remains open.

References · [Bianchi and Padurariu on bielliptic quadratic Chabauty](https://arxiv.org/abs/2212.11635) · [Division polynomials and multiplication maps, MIT 18.783 lecture 5](https://math.mit.edu/classes/18.783/2025/LectureSlides5.pdf).
