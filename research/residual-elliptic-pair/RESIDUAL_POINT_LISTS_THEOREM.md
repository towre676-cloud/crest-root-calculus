# The last three reflected rational twists: exact point lists

**Crest–Root / independent arithmetic supplement, 9 December 2026.**

## Theorem (computer-assisted, independently replayed)

Put

\[
C_{A;\mathbf r}:\quad y^2=A\prod_{i=1}^3(z^2-r_i^2).
\]

For each of

| Original twist | A | \(r_1,r_2,r_3\) | Certified \(\#\mathrm{Sel}_2(E_+/\mathbb Q)\) | Upper bound on \(H(z)\) | Independent exclusion through \(H(z)\le B\) |
|---|---:|---|---:|---:|---:|
| \(-85\), seed 18 | \(-85\) | 273, 28, 15 | 8 | **98,860,336** | **45,571,919,033,298** |
| \(-330\), seed 7 | 330 | 1518, 78, 55 | 8 | **2,402,813,982** | **2,578,520,727,433,496** |
| \(-2210\), seed 7 | 2210 | 1518, 78, 55 | 8 | **2,402,813,982** | **78,738,894,676,760** |

one has exactly the six projective rational points

\[
\boxed{C_{A;\mathbf r}(\mathbb Q)=\{(\pm r_1,0),(\pm r_2,0),(\pm r_3,0)\}.}
\]

No other rational point exists at any height. The point at infinity is not rational because \(A\notin \mathbb Q^{\times2}\); likewise \(z=0\) is not rational because \(-A\notin\mathbb Q^{\times2}\). The result does **not** classify nonrational abscissae over number fields, nor certify general effective Mordell termination.

In the source *quintic* coordinates, the exact abscissa lists are as follows (branch points have ordinate zero; the last entry denotes the one point at infinity):

* Seed 18, \(x=42/(z-273)\): \(\infty,-1/13,-6/35,-6/43,-7/43,-7/48\).
* Seed 7, \(x=132/(z-1518)\): \(\infty,-1/23,-11/120,-11/133,-12/133,-12/143\).

Both seed-7 twist equations have the same six rational branch abscissae, while their coefficients differ; no assertion about extension-field point sets is made.

The theorem combines an **independently derived, complete 2-Selmer calculation** with a **new effective height bound** and the separate **replayed six-class root-only/CRT height-gap certificate**. None of the three pieces alone establishes a full point list. All new computations use integers; the height-gap computation uses a compiled C++ integer enumerator and Python/SymPy only for prime enumeration, not elliptic rank calculations.

## 1. An independent complete 2-descent

The first degree-two quotient is

\[
E_+:\quad v^2=A\prod_{i=1}^3(u-r_i^2),\qquad (u,v)=(z^2,y).
\]

Scale to the monic integral cubic by \(X=A u,\;Y=A v\):

\[
Y^2=\prod_{i=1}^3(X-e_i),\qquad e_i=A r_i^2.
\]

Its full rational 2-torsion is the four points \(O,(e_1,0),(e_2,0),(e_3,0)\). For any nonzero affine point the standard complete 2-descent Kummer map is
\(P\mapsto ([X-e_1],[X-e_2])\); the third class is their product because \(Y^2=\prod(X-e_i)\). At \((e_i,0)\), substitute \((e_i-e_j)(e_i-e_k)\) for the zero component. Signed squareclasses of global points are supported on the prime divisors of \(2\prod_{i<j}(e_i-e_j)\). At every odd prime outside this set, the curve has good reduction and the local Kummer image is the entire unramified squareclass plane, so no further constraints are omitted.

| Twist | Signed generators \([-1,p_1,\ldots,p_s]\) | Dimension of ambient two-coordinate space | Independent local equations | Full Selmer dimension |
|---|---|---:|---:|---:|
| \(-85\) | -1,2,3,5,7,13,17,43 | 16 | 13 | **3** |
| \(-330\) | -1,2,3,5,7,11,13,19,23 | 18 | 15 | **3** |
| \(-2210\) | -1,2,3,5,7,11,13,17,19,23 | 20 | 17 | **3** |

**Why these are full local images, rather than sampled subsets.** For each relevant odd \(p\), the exact Kummer images of the four rational 2-torsion points are *distinct*. These four classes exhaust \(E(\mathbb Q_p)/2E(\mathbb Q_p)\): its order is precisely \(\#E(\mathbb Q_p)[2]=4\) for \(p\ne2\). At \(p=2\), the complete local quotient has order \(2\cdot\#E(\mathbb Q_2)[2]=8\). The four torsion points plus one additional true local point generate the full eight classes, with the following explicit rational abscissae:

| Twist | Extra 2-adic abscissa \(X\) | \(v_2(f(X))\) | Odd unit of \(f(X)\pmod8\) | Consequence |
|---|---:|---:|---:|---|
| \(-85\) | -55 | 2 | 1 | lifts to \(E(\mathbb Q_2)\) |
| \(-330\) | -53 | 0 | 1 | lifts to \(E(\mathbb Q_2)\) |
| \(-2210\) | -58 | 4 | 1 | lifts to \(E(\mathbb Q_2)\) |

At the real place, the three distinct real roots give exactly two components and a one-dimensional image. The standard-library checker calculates every local valuation and residue-class vector, constructs their orthogonal complements over \(\mathbb F_2\), then combines them in the signed global basis. The resulting nullspaces have exactly **eight** elements in each case, independently confirmed by exhausting all \(2^{16},2^{18},2^{20}\) global masks. All four rational torsion Kummer classes appear and span dimension two. Thus

\[
\#\mathrm{Sel}_2(E_+/\mathbb Q)=8,\qquad
\operatorname{rank}E_+(\mathbb Q)\le\dim\mathrm{Sel}_2-\dim E_+[2]=\boxed1.
\]

Only this rank *upper bound* is needed. The calculation does not assert that the extra Selmer class comes from a rational infinite-order point; it might instead represent nonzero \(\Sha(E)[2]\). Standard local Kummer cardinality, the global descent injection and rational elliptic finite generation are the established general theorems being used; the finite local images and final rank are independently checked, not inherited from PARI.

## 2. The rational S3 orbit provides the height inequality

Write \(w=z/m\), with \((q,m)=(13,21)\) or \((23,66)\). The order-three automorphism from the generic family acts by
\[
\rho(w)=\frac{w+3}{1-w},\quad
\rho^2(w)=\frac{w-3}{w+1},\quad\rho^3(w)=w.
\]

The pullbacks of \(dw/y\) and \(w\,dw/y\) have eigenvalues of primitive order three: the automorphism on \(J(C)\) satisfies \(1+\rho_*+\rho_*^2=0\). The elliptic images \(Q_i=\pi_+(\rho^iP)\) of a rational curve point have a sum in rational 2-torsion: subtract the orbit of a rational Weierstrass basepoint, whose elliptic images are 2-torsion, and apply the preceding Jacobian identity. Since the elliptic rank is at most one, their canonical heights \(\widehat h_i\) satisfy
\[
\max_i\widehat h_i\ge4\min_i\widehat h_i.
\]
Indeed the three free integer coefficients sum to zero, hence the largest absolute coefficient is at least twice the smallest (or the minimum is zero).

For a primitive \(w=a/b\), both Möbius transformations have determinant four and integral matrices with coefficient maximum at most three. Their primitive numerators and denominators have gcd dividing four. Direct inversion of the matrices shows
\[
\tfrac14H(w)\le H(\rho^i(w))\le4H(w),\quad i=1,2.
\]

Therefore all three elliptic abscissae \(u_i=\rho^i(w)^2\) satisfy
\[
\big|h(u_i)-2h(w)\big|\le\log16.
\]

Put \(s_1=q^2,\;s_2=((q+3)/(q-1))^2,\;s_3=((q-3)/(q+1))^2\), and \(f(u)=\prod(u-s_i)=u^3+a_2u^2+a_4u+a_6\). Elliptic duplication has the same rational first-coordinate map for every quadratic twist:
\[
\mathrm{dup}(u)=\frac{N(u)}{D(u)},\qquad
N=u^4-2a_4u^2-8a_6u+a_4^2-4a_2a_6,
\quad D=4f(u).
\]

After clearing common denominators and removing a common content factor, let \(N_h,D_h\) be primitive integral homogeneous quartics. The attached certificate gives integral homogeneous cubics \(U_a,V_a,U_b,V_b\), with the **same positive multiplier** \(M\), such that
\[
U_aN_h+V_aD_h=M a^7,
\qquad U_bN_h+V_bD_h=M b^7.
\]

For coprime \((a,b)\), the gcd of \(N_h(a,b),D_h(a,b)\) divides \(M\). The two identities and the coefficient \(\ell^1\)-norms establish the exact height distortion
\[
\big|h(\mathrm{dup}(u))-4h(u)\big|\le\log C_4,
\]
where
\[
\begin{array}{c|r|r}
q & C_4 &\text{verified integer upper bound on }H(z)\\ \hline
13 &256879880379392606778&98,860,336\\
23 &405391301440814269940268&2,402,813,982.
\end{array}
\]

Telescoping duplication gives \(|2\widehat h(Q_i)-h(u_i)|\le(\log C_4)/3\). Combine with the Möbius bound, put \(c=\log16+(\log C_4)/3\), and apply the rank-one height comparison. As in the standard three-projection inequality,
\[
\boxed{h(w)\le\frac56c}. 
\]

Since \(z=mw\), \(H(z)\le mH(w)\). Raising the resulting bound to the 18th power eliminates all logarithms and floating point:
\[
\boxed{H(z)^{18}\le m^{18}\,16^{15}\,C_4^5}. 
\]
The verifier computes each **floor 18th root by exact integer binary search**, yielding the two values above. It verifies the two degree-seven Bézout identities coefficient by coefficient and checks the same positive multiplier is used for both.

## 3. Independent six-class root-only height gap, now replayed

The original `Crest-Root-Residual-Height-Gap.zip` has SHA-256
`6426bdaaa5afa1843ecf1b7756566cf700c1b051bf1238eb3d21524a31f80c9c`.
It includes the original 24 descent receipts, local and global enumerators, CRT lattice engine, and a SHA-256 manifest. The fresh, unmodified `bash replay.sh` completed successfully:

* Exhaustive source descent: **129,545,136** assignments across 24 curves, yielding exactly six admissible signed factor-squareclass tuples for each of the three target sextics.
* Root-only prime classes: nine, nine and eight primes, respectively; all valid rational finite nonbranch points reduce to a branch at each prime and have an even positive factor valuation, forcing its linear factor to vanish modulo \(p^2\).
* Exact Chinese remainder lattices: **13,824 + 62,208 + 20,736 = 96,768** lattices of determinant \(Q=\prod p^2\), with Euclidean shortest vectors computed by exact Gauss reduction.
* Every vector in the displayed height boxes is either absent, nonprimitive, a known branch, or fails the exact integer square test. There are **zero** nonbranch squares on each curve. All original receipt and source hashes passed `sha256sum -c SHA256SUMS.txt`.

The independently checked nonbranch exclusion is therefore valid through the three height boxes given in the theorem. These boxes exceed the new rank-one height bounds by factors from about 32,000 to more than one million. A hypothetical rational nonbranch point would have to be **simultaneously below** the new upper bound and **strictly above** the independent lower bound. This is impossible.

The three curves therefore have only the six rational branch points, at all heights, completing the proof. The descent/CRT stage is a **complete finite computer-assisted proof** with standard integer arithmetic and explicitly listed squareclasses; it is not a deduction from sampled quadratic-Chabauty \(p\)-adic roots. No unverified Jacobian rank or \(\Sha\)-finiteness assumption enters.

## 4. Scope, application and replay

The proof is for three **rational-abscissa** sextics and their original rational twist charts. It does not independently close the other field extensions or the biquadratic census. The earlier 21 of 24 completed rational twist curves, together with these three, make 24 of 24 in the specific source panel **provided that the other 21 recorded completions retain their established certificates**. No claim of universal Mordell termination or height bounds for arbitrary genus-two curves is made.

From the extracted `Crest-Root-Residual-Height-Gap/`, run `bash replay.sh` to reproduce the independent gap and 129-million-assignment descent. Then, from this supplement directory, run

```sh
python certify_residual_completion.py --output residual_completion_receipt.json
```

The second command requires only Python's standard library. It recomputes the local Kummer images, exhaustive global squareclass kernel, exact Bézout identities and height roots, reads and cross-checks the freshly validated gap receipt, and prints the three point counts. The source-generated `height_bezout.json` is *untrusted proof data*: the checker multiplies its polynomials to verify both identities exactly. A publication-grade independent review should rerun both scripts, verify that the sextic equation matches the original quintic coordinate change, and inspect the standard local-descent and canonical-height inequalities stated above.