# Inert-17 V: the negative twist and the prime-41 certificate

**Theorem (computer-assisted).** For `K=Q(sqrt(2))`, the smooth projective curve

    y^2 = -2*(5880*x^5 + 11501*x^4 + 8630*x^3 + 3113*x^2 + 540*x + 36)

has exactly 24 K-points. The count is unchanged over `L=Q(sqrt(2),sqrt(3))`. This closes the five original census rows (114,K), (436,K), (46,L), (114,L), (436,L), over the appropriately scaled models. Relative to the source census of 991/1248, Pass IV certifies five different rows and this pass adds five, for a cumulative mathematical total of 1001/1248. No upstream repository or site update is included.

## Dependencies and replay

Use Python 3.10+ with assertions enabled. `./replay_twist.sh` recomputes the exact local squareclass bounds, covering/trace certificates, norm-height residues, all auxiliary rank bounds, terminal prime-41 sieve, rational-abscissa exclusion, and all transferred point records. The standard-library Python code depends on the exact local arithmetic and norm-height theory of PROOF.md and PASS3.md; PASS4.md describes the previous positive-twist proof and the general rank-one sieve mechanism. The previous pass's archived results are not a substitute for rerunning its independent certificate when verifying the cumulative count. The source Inert-17 proof is at commit `4994880b5018e58feae2cc3454df71eb13b57557`, `research/field-descent/quadratic/INERT17.md`. This is not a formal proof-assistant verification.

## 1. Cover and trace reduction

Use v=3+1/x, w=(v-3)^3 y, so w^2=-2F(v), where F is the product of the six branch forms

    v-3, v+2, 3v-1, 2v-3, 2v+1, 3v-2.

The transformations v->1-v and v->1/(1-v) lift as in PASS3. The common bad rational primes are 2,3,5,7. Over K, -2 and -1 have the same squareclass. The S-unit basis and proof of support are unchanged. With the negative squareclass, `twist.py` enumerates exactly 15 upper paths, eliminates six by rank-zero four-form covers and excludes nonrational points on another three by incompatible trace constraints. The remaining six paths force conjugation to be one of three conjugate reflections. A rational abscissa cannot realize any of these six paths (their norm ratio classes are nontrivial). Applying a rotation allows us to restrict to conjugate(v)=1-v, so v=(1+t sqrt(2))/2 for nonzero rational t. The two paths on this line are

    [58,91,0,78,46,0], [91,58,0,46,78,0].

Their ratio norm classes, in the order of the forms, are (-7,-7,1,14,14,1). Put A=25-2t^2, B=18t^2-1, C=4-2t^2. The six form norms, in order, are A/4,A/4,-B/4,C,C,-B/4. Thus A/B=7 times a rational square, C/B=-14 times a rational square. Necessarily A,B>0,C<0 (if B<0 then A>0). Since -ABC is a square or twice a square in Q, the only possible systems are

    A=7u^2, B=r^2, -C=14z^2;        (I)
    A=14u^2, B=2r^2, -C=7z^2.       (II)

System II is impossible modulo 256 after clearing the coprime denominator of t; `twist_transfer.py` checks all primitive projective charts. Specifically the three residues 14(25n^2-2m^2), 2(18m^2-n^2), 7(2m^2-4n^2) cannot all be squares mod 256. This includes the denominator-even chart. System I can be written

    u^2=(25-2t^2)/7, r^2=18t^2-1, z^2=(t^2-2)/7.  (1)

It has the exact solution t=5/3, u=5/3, r=7, z=1/3. At v=(3+5sqrt(2))/6 the ordinate w=245/18 satisfies w^2=-2F(v). Rotation and reflection and both ordinate signs give twelve distinct nonrational points, exhausting the six open paths as possible labels. The explicit abscissae are

    (-18 +/- 6sqrt(2))/35, (-47 +/- 10sqrt(2))/147, (-32 +/- 15sqrt(2))/28.

The last two discs must still be excluded before claiming completeness.

## 2. Norm-height isolation

The elliptic quotient has roots (-432,-54,16), with map X=72v(1-v), Y=72w. The rational twists of scales -2 and -1 have rank one by exact two-descent and the points (891,33075) and (78,1470). Their two character points multiplied by 24 give smooth, formal, independent logarithms at inert 11. `twist_transfer.py` recomputes the stored basis with `formal_witness`. The diagonal norm-height coefficients modulo 11^5 are 9350 and 41591; the scaled log coefficients are 34328 and 101510 modulo 11^5. The analytic norm-height identity and derivative estimates are those in PROOF.md.

`twist_contents.py` restricts local homogeneous content upper sets to each reflection path and system (1), using integral ball arithmetic and both rational parameter charts. At each bad place the possible content triple is unique:

| rational prime | content triple |
| --- | --- |
| 2 | (3456,4032,4032) |
| 3 | (1152,864,864) |
| 5 | (0,288,288) |
| 7 (each place) | (576,576,576) |

The only norm-log RHS is `(576 log_11(10/3),576 log_11(10/3))`, namely `(135113,135113)` modulo 11^5. All uncertain squareclasses are retained; a discarded cell is incompatible with a necessary squareclass or square equation. The Kummer composition applies three doublings before tripling, with an early termination on certified smooth reduction. Normalized homogeneous multiplication pairs commute (their degrees agree and their coefficients of the leading numerator monomial are 1). The retained content upper sets cover all smooth source images at every bad place.

Both paths retain four rational parameter discs through every depth 2..5. No surviving branch residue or reciprocal-chart disc is omitted. The exact level-five residues, and derivative digits of the first scalar norm-height function, are

| t mod 11^5 | t mod 121 | derivative mod 11 | status |
| --- | --- | --- | --- |
| 53682 | 79 | 9 | -5/3 |
| 71249 | 101 | 2 | open before prime 41 |
| 89802 | 20 | 9 | open before prime 41 |
| 107369 | 42 | 2 | 5/3 |

The derivative estimates from PROOF.md (valid on the nonbranch integral chart and its reciprocal, including after restriction to t) imply injectivity on each depth-two disc: finite differences with increment 121 compute the derivative modulo 11; the derivative remains a unit throughout the disc, and the first-order remainder has valuation strictly higher than that of the increment. Each disc permits at most one global reflection parameter. There is no finite denominator bound assumption.

## 3. Prime 41 excludes the open discs

Five rank-one quotient models are obtained from triple products of the four square expressions in (1) (including t^2), and the product of all four after inversion of t^2. `twist_models.py` derives their coefficients and verifies the rank upper bounds and nonzero formal parameters of the known points. Only two of these curves are required at the terminal prime:

    E_A: Y^2=X(X+14)(X+3150), X=-252t^2, Y=1764 t u r.
    E_B: Y^2=X(X-7)(X-252), X=126t^2, Y=882 t r z.

The known points from t=5/3 are P_A=(-700,34300), P_B=(350,3430). For each E, h=#E(F_11) (16 and 8 respectively). The formal parameter of [h]P has valuation exactly one; since odd good reduction injects torsion over Q_11, P is non-torsion, and the rank upper bound of one is attained. Moreover P=kG+T for a generator G modulo torsion has 11-prime index k. Otherwise [h]P would have formal valuation at least two. For any rational R=nG+S the 11-integral ratio lambda=n/k is obtained mod 11 from the first formal parameter digit of [h]R divided by that of [h]P. The sign of Y only changes its sign, so use the absolute class min(lambda mod 11,-lambda mod 11).

The formal digits at the two open residues 20 and 101 give absolute classes (5,4) on these two curves; the known discs give (1,1). The arithmetic is checked in `twist_mw.py` using exact Jacobian-coordinate formulas and independent rational multiplication for the basis points. At 41 both groups have order 44. Multiplication by 4 kills the prime-to-11 part, and both [4]P have exact order 11. Any rational point has coefficient modulo 11 determined by the same lambda as at 11, since k is an 11-adic unit. Test the three homogenized square expressions of (1), and t^2, over the entire projective parameter line over F_41. There are six finite residues and no infinity:

| t mod 41 | abs(lambda_A) | abs(lambda_B) |
| --- | --- | --- |
| +/-4 | 0 | 0 |
| +/-6 | 4 | 5 |
| +/-12 | 1 | 1 |

The pair (5,4) never occurs. This is the complete finite-field enumeration, not a sample. Thus both remaining reflection discs are excluded, and the twelve known nonrational points are all nonrational points over K.

## 4. Rational abscissae

If v is rational, -F(v) or -2F(v) is a square in Q. Away from the six branches, the two rational squareclass upper sets have nine and six paths respectively. `twist_rational.py` eliminates six in each by rank-zero four-form covers and torsion bounds of four. The three remaining paths are precisely the paths of v=2,1/2,-1. For each path, its local-content upper sets give a single exact RHS; the rational-parameter height sieve at 11 retains a single depth-two disc and exactly the known centre through depth five. The derivative has a unit component and the same analytic estimate certifies uniqueness at arbitrary depth. Hence the rational-abscissa list consists of the six branch points including infinity and the six points above x=-1,-2/5,-1/4, corresponding to v=2,1/2,-1. Together with the twelve nonrational points this gives 24 projective points.

## 5. Transfer and original rows

The two independent differentials of the elliptic projections show J(C) is Q-isogenous to E^2. Over L the character twists of scales -2,-1,-6,-3 have ranks 1,1,0,0. The additional characters therefore contribute no free rank and Gal(L/K) acts trivially on J(L) modulo torsion. Both 23 and 73 are completely split good primes, and the orders of J over the residue fields are 576 and 5776, gcd 16. All sixteen rational 2-torsion points already exist by the six rational branch points. Odd unramified degree-one reduction injects torsion, so the torsion group has exponent two. Embedding at the rational point at infinity, we obtain 2sigma(P) linearly equivalent to 2P for sigma fixing K. If distinct, both points would have to be Weierstrass points by uniqueness of the genus-two degree-two pencil, and those are rational. Hence every L-point descends to K.

The census source is `https://github.com/towre676-cloud/crest-root-calculus/blob/4994880b5018e58feae2cc3454df71eb13b57557/research/field-descent/census.json.gz`, containing 1248 rows. The five matching rows were extracted from the compressed register and are transcribed as ROWS in `twist_transfer.py`. This pass rechecks the field identities, polynomial scaling, ranks, torsion bound, and all 115 affine records. For L with defining polynomial T^4-10T^2+1, sqrt(2)=(T^3-9T)/2 and sqrt(3)=(11T-T^3)/2. Scaling y by sqrt(1/2) or sqrt(3/2) handles the -1 and -3 source models. Exact point lists are in `twist_five_completed_rows.json`; the single point at infinity is recorded for each. The common x-denominator in the indicated power basis is 5880 for all five rows (not a general height bound). No additional complete targets or general effective Mordell claim are made.
