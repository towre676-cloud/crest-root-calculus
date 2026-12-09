"""Exact dual three-isogenies and tripling composition over Q[A,A^-1].

The reverse kernel and rational target shift are explicit. The x-coordinate
composition is checked by exact rational-function equality to [3] on A=1;
homogeneity proves the same for every rational A!=0. Requires SymPy.
"""
import json
import sympy as s

X, A, T = s.symbols("X A T")
SHAPES = {
    "18": ((273,28,15),21,-1323,82153,9937200,-125062161),
    "7": ((1518,78,55),66,-13068,2378773,3245256300,-37234772916),
}


def models(roots):
    q = [i*i for i in roots]
    S = sum(q)
    Q = sum(q[i]*q[j] for i in range(3) for j in range(i))
    P = s.prod(q)
    f = X**3-A*S*X**2+A*A*Q*X-A**3*P
    g = X**3+A*Q*X**2+A*A*S*P*X+A**3*P**2
    return f,g,S,Q,P


def velu(poly,abscissa):
    v = 2*s.diff(poly,X).subs(X,abscissa)
    h = poly.subs(X,abscissa)
    return (X+v/(X-abscissa)+4*h/(X-abscissa)**2,
            1-v/(X-abscissa)**2-8*h/(X-abscissa)**3)


def x_tripling(poly,a2):
    deriv = s.diff(poly,X)
    x2 = s.cancel(deriv**2/(4*poly)-a2-2*X)
    y2_over_y = -1+s.cancel(deriv*(X-x2)/(2*poly))
    return s.cancel(poly*(y2_over_y-1)**2/(x2-X)**2-a2-x2-X)


def verify(shape):
    roots,m,r,delta,rd,dd = SHAPES[shape]
    f,g,S,Q,P = models(roots)
    d = A*rd
    b2,b4,b6 = A*Q,A*A*S*P,A**3*P**2
    psi3 = (3*d**4+4*b2*d**3+6*b4*d*d
            +12*b6*d+4*b2*b6-b4*b4)
    assert s.expand(psi3)==0
    vx,vy = velu(g,d)
    u = s.Rational(1,3*m)
    beta_x = u*u*(vx-A*dd)
    beta_y_over_y = u**3*vy
    assert s.cancel((g*beta_y_over_y**2 -
                     f.subs(X,beta_x)).subs(X,A*T))==0
    assert s.cancel((s.diff(beta_x,X) -
                     (1/u)*beta_y_over_y).subs(X,A*T))==0
    # The x-coordinate composition agrees with multiplication by 3,
    # checked on the A=1 model. Each map is homogeneous in the twist:
    # X->A*T, so the equality lifts to arbitrary nonzero A.
    f1,g1 = s.expand(f.subs(A,1)),s.expand(g.subs(A,1))
    ax_v,_ = velu(f1,r)
    ax = s.cancel(m*m*(ax_v-delta))
    v = 2*s.diff(g1,X).subs(X,rd)
    h = g1.subs(X,rd)
    comp = s.cancel((ax+v/(ax-rd)+4*h/(ax-rd)**2-dd)/(9*m*m))
    assert s.cancel(comp-x_tripling(f1,-S))==0
    return {
        "shape":shape,
        "dual_kernel_x_div_A":rd,
        "dual_shift_div_A":dd,
        "reverse_differential_factor":3*m,
        "dual_target_identity_over_QA":True,
        "dual_composition_x_equals_tripling":True,
        "all_nonzero_rational_twists_by_homogeneity":True,
    }


if __name__=="__main__":
    print(json.dumps([verify(k) for k in SHAPES],indent=2))
