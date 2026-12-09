"""Exact S3 lifts, quadratic three-torsion fields and X0(3) parameters.

All identities are rational/symbolic and hold for every nonzero A, since
multiplying the sextic by A leaves its rational automorphism lifts unchanged.
Requires SymPy; no numerical or Mordell-Weil rank assumptions.
"""
import json
import sympy as s

z, X = s.symbols("z X")
SHAPES = {
    "shape18": ((273,28,15),21,-1323,43,75852),
    "shape7": ((1518,78,55),66,-13068,133,2317392),
}


def j_invariant(a2,a4,a6):
    b2,b4,b6=4*a2,2*a4,4*a6
    c4=b2*b2-24*b4
    c6=-b2**3+36*b2*b4-216*b6
    return s.cancel(s.Rational(1728)*c4**3/(c4**3-c6**2))


def verify(shape):
    roots,m,R,d,k = SHAPES[shape]
    F=s.prod(z*z-r*r for r in roots)
    rho=s.cancel(m*(z+3*m)/(m-z))
    yfactor=s.cancel(-8*m**3/(m-z)**3)
    assert s.cancel((m-z)**6*F.subs(z,rho)-(8*m**3)**2*F)==0
    rho2=s.cancel(rho.subs(z,rho))
    rho3=s.cancel(rho2.subs(z,rho))
    y3=s.cancel(yfactor*yfactor.subs(z,rho)*
                yfactor.subs(z,rho2))
    assert s.cancel(rho3-z)==0 and y3==1
    # Sigma(z,y)=(-z,y), and Sigma rho Sigma=rho^-1, including y lifts.
    assert s.cancel(-rho.subs(z,-z)-rho2)==0
    assert s.cancel(yfactor.subs(z,-z)-
                    yfactor*yfactor.subs(z,rho))==0
    assert [s.cancel(rho.subs(z,x)) for x in
            (roots[0],-roots[1],roots[2])] == [
            -roots[1],roots[2],roots[0]]
    sq=[r*r for r in roots]
    S=sum(sq)
    Q=sum(sq[i]*sq[j] for i in range(3) for j in range(i))
    P=s.prod(sq)
    f=X**3-S*X**2+Q*X-P
    psi=3*X**4-4*S*X**3+6*Q*X**2-12*P*X+4*S*P-Q*Q
    assert s.expand(psi.subs(X,R))==0
    factors=s.factor_list(psi)[1]
    assert sorted(s.degree(poly,X) for poly,mult in factors)==[1,3]
    assert s.Poly([poly for poly,mult in factors
                   if s.degree(poly,X)==3][0],X,domain=s.QQ).is_irreducible
    assert f.subs(X,R)==-d*k*k
    t=s.Rational((roots[0]-roots[1]+roots[2])**2,m*m)
    jp=j_invariant(-S,Q,-P)
    jm=j_invariant(Q,S*P,P*P)
    assert jp==s.cancel((t+27)*(t+3)**3/t)
    assert jm==s.cancel((t+27)*(t+243)**3/t**3)
    assert not s.denom(jp)==1
    return {
        "shape":shape,"root_triple":roots,
        "S3_rotation_scale_m":m,
        "rho_z":"m*(z+3m)/(m-z)",
        "rho_y_over_y":"-8m^3/(m-z)^3",
        "rho_order":3,"s3_reflection_relation":True,
        "modular_parameter_X0_3":str(t),
        "j_plus":str(jp),"j_minus":str(jm),
        "kernel_x_div_A":R,
        "kernel_y_over_A":"%s*sqrt(-%s*A)"%(k,d),
        "rational_three_torsion_iff":"-%s*A is square in Q"%(d),
        "psi3_linear_plus_irreducible_cubic":True,
    }


if __name__=="__main__":
    print(json.dumps([verify(n) for n in SHAPES],indent=2))
