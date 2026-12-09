"""Uniform symbolic 3-isogeny identities over Q[A,A^-1] for two root shapes.

For every nonzero rational A, write E+(A): Y^2=X^3-A*S*X^2+A^2*Q*X-A^3*P
and E-(A): W^2=X^3+A*Q*X^2+A^2*S*P*X+A^3*P^2,
where S=sum(r_i^2), Q=sum(r_i^2*r_j^2), P=prod(r_i^2).
Checks the rational kernel, Vélu quotient, isomorphism and differentials.
No rank, basis, or point-list completeness claim.
"""
import json
import sympy as s

X, A, T = s.symbols("X A T")
SHAPES = {
    "shape18": ((273, 28, 15), 21, -1323, 82153),
    "shape7": ((1518, 78, 55), 66, -13068, 2378773),
}


def verify(shape):
    roots, m, R, delta = SHAPES[shape]
    squares = [r*r for r in roots]
    S = sum(squares)
    Q = sum(squares[i]*squares[j]
            for i in range(3) for j in range(i))
    P = s.prod(squares)
    a2, a4, a6 = -A*S, A**2*Q, -A**3*P
    b2, b4, b6 = A*Q, A**2*S*P, A**3*P**2
    f = X**3+a2*X**2+a4*X+a6
    g = X**3+b2*X**2+b4*X+b6
    r = A*R
    psi = 3*r**4+4*a2*r**3+6*a4*r*r+12*a6*r+4*a2*a6-a4*a4
    assert s.expand(psi)==0
    v = 2*s.diff(f, X).subs(X, r)
    h = f.subs(X, r)
    w = 4*h+r*v
    vx = X+v/(X-r)+4*h/(X-r)**2
    vy = 1-v/(X-r)**2-8*h/(X-r)**3
    quotient = (vx**3+a2*vx**2
                +(a4-5*v)*vx+(a6-4*a2*v-7*w))
    # X=A*T removes the common quadratic twist parameter
    # without changing a polynomial identity for all A!=0.
    assert s.cancel((f*vy**2-quotient).subs(X,A*T))==0
    xx = m*m*(vx-A*delta)
    yy = m**3*vy
    assert s.cancel((f*yy**2-g.subs(X,xx)).subs(X,A*T))==0
    assert s.cancel(
        (s.diff(xx,X)-s.Rational(1,m)*yy).subs(X,A*T))==0
    numerator, denominator = s.fraction(s.cancel(xx.subs(A,1)))
    assert s.degree(numerator,X)==3 and s.degree(denominator,X)==2
    return {
        "shape":shape,
        "branch_roots":roots,
        "S":int(S), "Q":int(Q), "P":int(P),
        "kernel_x_div_A":R,
        "isomorphism_m":m,
        "isomorphism_shift_div_A":delta,
        "velu_v_div_A2":int(s.cancel(v/A**2)),
        "velu_f_kernel_div_A3":int(s.cancel(h/A**3)),
        "identities_over":"Q[A,A^-1]",
        "degree":3,
        "velu_and_target_equations_checked":True,
        "differential_checked":True
    }


if __name__ == "__main__":
    print(json.dumps([verify(k) for k in SHAPES],indent=2))
