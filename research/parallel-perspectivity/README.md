# Parallel perspectivity on seeded curves and fields

A curve seed and a separate field seed determine an equation, a field presentation and three distinct projection centers. Each center sees the same point. The program checks their common source in exact arithmetic. It records a finite-window conclusion for every successful run and a separate global certificate when one is available.

## Run

Use Node 18+ for the seeded generator and browser-compatible prime-field replay. Python 3.9+ and cypari2 with PARI/GP are required for number-field computations. Keep the adjacent curve-generator/engine.mjs module in place.

    node make-job.mjs 5 4 superimposed Q > job.json
    python survey.py job.json --window 3 > result.json
    node make-job.mjs 3729 4 blind biquadratic > quartic.json
    python survey.py quartic.json --window 1
    python campaign.py
    python exhaust.py
    node replay-shadows.mjs

The six draw arguments are curve seed, field seed, curve mode, field mode, field degree and blind genus. Seeds are unsigned 32-bit integers. Field choices are Q, quadratic, biquadratic and eisenstein. The final degree argument for the field is used by eisenstein (2–12). The blind genus ranges from 2 to 5. In the superimposed genus-two family a parameter s and a quadratic twist are seeded. The six branch points are the orbit of s under x↦1−x and x↦1/x. Moving s to infinity gives the exported quintic. The arithmetic search rediscovers its centers from the coefficients. Distinct seeds can repeat a curve. Blind input uses the published Crest–Root v1 generator and rejects repeated polynomial roots.

## Arbitrary field input and the finite scope

Supply any monic irreducible integral defining polynomial for K, ascending coefficients. Use [0,1] for Q. Each model coefficient may be an integer, a rational string, or a power-basis element encoded as an array of integers or {"numerators":[...],"denominator":q}. The field element v denotes the chosen polynomial's root. The model is either {"f":[...]} for a smooth odd-degree hyperelliptic curve y²=f(x), or {"F":[row0,row1,...]} where row i lists coefficients of y in the coefficient of x^i of a plane polynomial monic in y. The general plane calculation concerns affine points in the indicated chart. The field degree and coefficients are unrestricted in the imported format. For an explicit plane example see receipts/plane-cubic-field.json.

For H=--window check every distinct x=(n₀+...+n₍ₘ₋₁₎vᵐ⁻¹)/d with 1≤d≤H, |nᵢ|≤H and coprime tuple. Every vertical coordinate in K is allowed. This is a basis-dependent coefficient box. Larger field degrees and bounds can be expensive. The command refuses the box before enumeration if its raw size exceeds --max-inputs. No partial run is called exhaustive.

## Why independent fibres give a check

Each pencil is t=z+k/z with z=x−r, k nonzero. In the shifted parabola coordinates (z,z²) every secant joins z and k/z and passes through (0,−k). Its slope is t. The centers have distinct poles in the original chart. For each slope attained by some abscissa in the box, reduce the full source equation F(r+z,Y) modulo z²−tz+k. The remainder has the form a(Y)z+b(Y). Its norm is

    R(Y)=b(Y)²+t a(Y)b(Y)+k a(Y)².

Factor R over K, take its linear roots, recover z, and substitute into both original equations. If a=b=0 at a root of R, solve the fibre quadratic explicitly. This also handles tangent fibres. The finite pole x=r is checked separately when it lies in the box. This computation can find a second point outside the box on the same secant. Only the points inside the box enter the cross-check. The other path factors F(x,Y) vertically for every x in the box. The program requires exact equality of point sets for every pencil. These replays use the same PARI polynomial factorization library.

The browser performs a separate calculation over a good prime of residue degree one for the selected field presentation. It enumerates every residue point, checks every quartic eliminant for each pencil, and shows the attainable pairs of slopes in the Cartesian product of their individual images. Infinity is included. An empty cell excludes that pair at the displayed prime. This does not bound a number-field height. For the seeded Q-models changing the field can change the available primes; at the same degree-one residue field the reduced rational curve is the same.

## The parallel overlay and its universal membership test

Let F(X,Y) have degree at most n in X. Fix a pole r and choose n+1 distinct nonzero k in K. For a proposed x≠r put z=x−r and t_k=z+k/z. The two abscissae in this pencil fibre are x and x′_k=r+k/z. Its elimination equation at the proposed y is exactly

    R_k(t_k,y)=F(x,y) F(x′_k,y).

This follows from the norm of the linear remainder above. All n+1 equations vanish on a true point. If F(x,y)≠0, all n+1 distinct mates would have to be roots of F(X,y), which has degree at most n and is nonzero. This proves equivalence everywhere off the pole over any number field. Handle x=r in the source chart. For the parabola the centers with common r and different k lie on one vertical line. For a quintic, five tests can all give a false positive: on y²=(x−2)(x−3)(x−4)(x−5)(x−6), take (x,y)=(1,0), pole 0 and k=2,…,6. The sixth parameter k=7 rejects it.

The Python run computes the K-rational roots in Y of each unfiltered eliminant, intersects the ordinate sets at each x, and compares the resulting pairs to the separate vertical factorization. The browser also runs an exact integer power-basis calculation in the selected number field for every seed, before displaying any recorded global result. Its live coordinate window allows the first min(2,[K:Q]) coefficients of both coordinates to run from −2 to 2, with other coefficients zero. This browser window and the larger all-ordinates Python window are labeled separately. The universal equivalence concerns membership at a proposed point. The projections keep y, so their joint image can still have unbounded coordinates without an additional arithmetic theorem.

## What slope differences would have to prove

At a common pole r the slopes satisfy tᵢ−tⱼ=(kᵢ−kⱼ)/(x−r). A finite independently certified set of nonzero slope differences D therefore gives the explicit candidates x=r+(kᵢ−kⱼ)/d for d∈D, together with the pole. More generally, if arithmetic supplies h(tᵢ−tⱼ)≤B for all non-pole points, the absolute logarithmic height satisfies

    h(x) ≤ B+h(kᵢ−kⱼ)+h(r)+log 2.

This is the usual sum and product height inequality over any number field. Conversely h(tᵢ−tⱼ)≤h(x)+h(kᵢ−kⱼ)+h(r)+log 2. Thus bounding the difference by using its defining identity alone restates the height problem. The independently bounded elliptic images in the completed cases supply the extra arithmetic input.

## When a global bound is certified

On a smooth quintic, a branch-pairing involution defined over K that exchanges all six geometric branch values in pairs must exchange infinity with a finite K-root r of f. In z=x−r its action must be z↦k/z. Write H(z)=f(r+z)/z, L=leading(H), c=H(0). Reversing the quartic requires k⁴=(c/L)² and z⁴H(k/z)=(c/L)H(z). Factoring that polynomial in k over K and testing the identity exhausts those candidates with no center-height cutoff. Reject any matching fixing a branch value. For a lift of order two require c=Lk² and q²=k in K. Write h₃ and h₂ for the cubic and quadratic coefficients of H. The two signs of q yield

    t=z+k/z,    T=L t,    W=L y(z+q)/z²,
    W²=(T+2qL)(T²+h₃T+L(h₂−2kL)).

Check the identity as a rational function over K. A complete image is available when a certified Mordell–Weil rank upper bound is zero. Here PARI ellrank gives upper and lower bounds over Q. For a rational target over a multiquadratic input field, sum bounds for the quadratic character twists including the trivial character. A degree n power-of-two field containing n−1 distinct quadratic subfields is multiquadratic, since their compositum contributes exactly that many nontrivial quadratic characters. Torsion is enumerated on the actual field with elltors, including combinations of all returned generators. Pull back every finite torsion abscissa, the pole x=r, and the projective point at infinity. Every finite candidate is checked on the original curve. All completed projections must give identical point sets. Fiber discovery still works over other fields, where the implemented rank path can return open. A positive rank bound interval with positive upper endpoint alone does not prove positive rank.

For a completed run the receipt contains the exact point list, a common positive integer clearing the denominators of every finite x in the specified integral power basis, and an integer upper bound on absolute multiplicative x-height. For rational abscissae the height is max(|numerator|,denominator). More generally the primitive integral minimal polynomial gives H(x)^deg(x) equal to its Mahler measure, bounded by its coefficient 1-norm. Infinity has projective x-height 1. The common denominator need not itself occur as an individual denominator.

## Recorded experiments

The campaign runs both curve modes on seeds 0–15 at field seed 4, over Q, Q(√6), Q(√6,√−7) and a seeded cubic field. It adds blind seeds 3729 and 5241 in all four fields and one draw at each blind genus 3–5. All 139 runs agree within the H=1 box. These comprise 135 distinct expanded equation and field pairs. Five runs yield complete global lists for five distinct input pairs. The additional plane curve over a cubic field has coefficients in that field and two in-box points, including an abscissa outside Q.

Seed 5 in the superimposed family has three liftable centers over Q. All six quotient maps certify the same six points, five finite branch points and infinity. Their affine x values are −1/7, −3/13, −3/8, −4/13 and −4/15. The maximum height is 15. Seed 13 gives the quadratic twist obtained by multiplying this quintic by −3/2; its branch abscissae agree with seed 5. Blind seed 3729 gives exactly two points over Q and four over both quadratic and biquadratic fields in this run. Blind seed 5241 has rank one on both rational elliptic quotients and remains globally open in this experiment. The three symmetrically related centers of the deliberate family supply separate arithmetic and fibre checks; their ranks are not independent statistical observations.

The full-menu census goes beyond that seeded sample. Sixteen orbit parameters times six signed twists allow at most 96 expanded equations. The generator attains 96 distinct equations by seed 436. All were crossed with the rationals, all eight quadratic fields and all four biquadratic fields on the menu. Across these 1,248 distinct model/field inputs, the rank-zero method certified 114 complete lists, each consisting of the six branch points including infinity. The breakdown is 28 of 96 rational, 84 of 768 quadratic and 2 of 384 biquadratic cases. The other 1,134 retain their open status. The six branch values are rational by construction; the certificates prove their exhaustiveness over the selected field. Field and curve seeds outside the representative list can yield identical mathematical inputs. The browser matches the equation and field before reusing a global result. Each field's full arithmetic records are under full-menu as a compressed JSON array. Independent finite-window and good-prime replays run on every one of the 1,248 inputs.

The open general problem is to produce bounded global arithmetic images or a bounded simultaneous image for every input curve and number field. An agreement of finite projections, any number of additional seeds, or another finite window does not prove that coverage theorem.
