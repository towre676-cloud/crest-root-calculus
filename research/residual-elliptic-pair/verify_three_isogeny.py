"""Exact degree-three rational isogenies between the two elliptic quotients.

Requires SymPy. Verifies three-torsion, Vélu formulas, rational coordinate
change and equality of the target equation by exact polynomial arithmetic.
No claim about elliptic rank, generators, or genus-two point completeness.
"""
from __future__ import annotations
import json
import sympy as sp

from verify import CASES, cubics, monic_weierstrass

X = sp.symbols("X")
# Kernel x-coordinate, positive scale m, target-coordinate translation.
DATA = {
    "-85": (112455, 21, -6983005),
    "-330": (-4312440, 66, 784995090),
    "-2210": (-28880280, 66, 5257088330),
}


def check(name):
    A, roots = CASES[name]
    cp, cm = cubics(A, roots)
    a2, a4, a6 = (sp.Integer(monic_weierstrass(cp)[i]) for i in (1, 3, 4))
    b2, b4, b6 = (sp.Integer(monic_weierstrass(cm)[i]) for i in (1, 3, 4))
    r0, m, shift = map(sp.Integer, DATA[name])
    f = X**3 + a2*X**2 + a4*X + a6
    F = X**3 + b2*X**2 + b4*X + b6
    # For a1=a3=0, psi_3 is 3x^4+b2x^3+3b4x^2+3b6x+b8.
    psi3 = 3*X**4 + 4*a2*X**3 + 6*a4*X**2 + 12*a6*X + 4*a2*a6-a4*a4
    assert sp.expand(psi3).subs(X, r0) == 0
    f_r = sp.expand(f).subs(X, r0)
    v = 2*sp.diff(f, X).subs(X, r0)
    w = 4*f_r+r0*v
    va4 = a4-5*v
    va6 = a6-4*a2*v-7*w
    # Vélu quotient by the Galois-stable subgroup {O, ±P}, x(P)=r0.
    vx = X+v/(X-r0)+4*f_r/(X-r0)**2
    vy_over_y = 1-v/(X-r0)**2-8*f_r/(X-r0)**3
    assert sp.cancel(f*vy_over_y**2 -
                     (vx**3+a2*vx**2+va4*vx+va6)) == 0
    # Rational isomorphism from Vélu quotient to E-:
    # x_velu = x_minus/m²+shift, y_velu = y_minus/m³.
    xx = sp.cancel(m*m*(vx-shift))
    yy_over_y = sp.cancel(m**3*vy_over_y)
    assert sp.cancel(f*yy_over_y**2-F.subs(X, xx)) == 0
    numerator, denominator = sp.fraction(xx)
    assert sp.degree(numerator, X) == 3 and sp.degree(denominator, X) == 2
    # Pullback invariant differential dXX/Y_minus = (1/m)dX/Y_plus.
    assert sp.cancel(sp.diff(xx, X)-sp.Rational(1, m)*yy_over_y) == 0
    return {
        "twist": name,
        "kernel_x": int(r0),
        "Eplus_a2_a4_a6": [int(a2),int(a4),int(a6)],
        "Eminus_a2_a4_a6": [int(b2),int(b4),int(b6)],
        "velu_v": int(v),
        "velu_f_at_kernel": int(f_r),
        "velu_a2_a4_a6": [int(a2),int(va4),int(va6)],
        "isomorphism_m": int(m),
        "isomorphism_shift": int(shift),
        "psi3_at_kernel": 0,
        "target_equation_identity": True,
        "velu_quotient_identity": True,
        "map_numerator_degree": 3,
        "differential_scale": "1/"+str(m),
    }


if __name__ == "__main__":
    print(json.dumps([check(t) for t in CASES], indent=2))
