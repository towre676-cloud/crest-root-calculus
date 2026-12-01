# A point on the fixed four-cover

The specific four-cover serialized in the earlier Gaussian-quintic certificate has an F-rational point. Its image on the original elliptic curve, with the existing norm signs, is P₂ + 2G + 2P₄. Here G is the marked point and P₂,P₄ are the new points in original Selmer masks 2,4.

The four projective coordinates in point.json use the existing basis 1,α,α²,α³ of the degree-40 field. Run Python 3 with cypari2 installed on verify_point.py. The verifier checks εZ²=(s−θ)/A exactly, then evaluates the relative norm and the signed original elliptic covering map. The output records each identity.

The reconstruction tested P₂+2B for the eight sums B of G,P₂,P₄. Recovering the quartic parameter uses a square root in the original cubic étale algebra and inversion of its known conic parametrization. Put w=(s−θ)/ε and let e₁,e₂,e₃,e₄ be the elementary symmetric functions of its four conjugates. For d=±√e₄ solve the quartic (b²+2d−e₂)²=4(e₁+2b)(e₃+2bd). A root with A=e₁+2b≠0 and C=(b²+2d−e₂)/2 gives Z=(w²+bw+d)/(Aw+C), satisfying AZ²=w. The successful translate is B=G+P₄. Its final algebra identity is checked directly.

This supplies a global origin on the precise earlier four-cover. Its elliptic projection does not yield an additional point on the source curve over ℚ(i).
