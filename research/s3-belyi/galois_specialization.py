#!/usr/bin/env python3
"""Exact Galois group of the sixfold S3 modular/Belyi specialization.

For rational t != 0,-27, the splitting field of
    Phi_t(Q)=Q^6-(t+18)Q^4+(2t+81)Q^2-t
has group 1,C2,C3, or S3.  Determine it from whether t is a rational
square and whether the cubic in X=Q^2 has a rational root.

Requires sympy for exact factoring over Q; Frobenius calculation uses
finite-field polynomial factorization, not heuristic irreducibility.
"""
from fractions import Fraction as F
from math import isqrt
import argparse,json
import sympy as s
from recognize_s3 import modular_t

X,Q=s.symbols('X Q')


def is_rational_square(v):
    v=F(v)
    if v<0:return False
    a,b=v.numerator,v.denominator
    return isqrt(a)**2==a and isqrt(b)**2==b


def cubic(t):
    t=F(t)
    a=s.Rational(t.numerator,t.denominator)
    return s.Poly(X**3-(a+18)*X**2+(2*a+81)*X-a,X,domain=s.QQ)


def sextic(t):
    t=F(t)
    a=s.Rational(t.numerator,t.denominator)
    return s.Poly(Q**6-(a+18)*Q**4+(2*a+81)*Q**2-a,Q,domain=s.QQ)


def group(t):
    t=F(t)
    if t in (0,-27):raise ValueError('Ramified specialization')
    g=cubic(t)
    linear=any(p.degree()==1 for p,_ in s.factor_list(g)[1])
    square=is_rational_square(t)
    if linear and square: label,deg='trivial',1
    elif linear and not square: label,deg='C2',2
    elif not linear and square: label,deg='C3',3
    else: label,deg='S3',6
    patterns={'trivial':[1]*6,'C2':[2]*3,'C3':[3]*2,'S3':[6]}
    actual=sorted([f.degree() for f,e in s.factor_list(sextic(t))[1] for _ in range(e)])
    assert actual==patterns[label],(t,label,actual)
    return {'t':str(t),'group':label,'order':deg,
            't_rational_square':square,'cubic_rational_root':linear,
            'sextic_factor_degrees':actual,
            'cubic_discriminant':str(256*t*(t+27)**2)}


def frobenius(t,p):
    if p<5 or not s.isprime(p):raise ValueError('Require prime p>=5')
    t=F(t)
    if (t.numerator*t.denominator*(t.numerator+27*t.denominator))%p==0:
        raise ValueError('Bad reduction at p')
    a=(t.numerator*pow(t.denominator,-1,p))%p
    ls=pow(a,(p-1)//2,p)
    g=s.Poly(X**3-(a+18)*X**2+(2*a+81)*X-a,X,modulus=p)
    fac=sorted([f.degree() for f,e in s.factor_list(g)[1] for _ in range(e)])
    if ls==p-1:
        assert fac==[1,2]
        sextic=[2,2,2]
    elif fac==[3]:
        sextic=[3,3]
    else:
        assert fac==[1,1,1]
        sextic=[1,1,1,1,1,1]
    h=sextic
    raw=s.Poly(Q**6-(a+18)*Q**4+(2*a+81)*Q**2-a,Q,modulus=p)
    actual=sorted([f.degree() for f,e in s.factor_list(raw)[1] for _ in range(e)])
    assert actual==h,(t,p,actual,h)
    return {'p':p,'cubic':fac,'sextic':h,
            'character_t':-1 if ls==p-1 else 1}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('t',type=F)
    parser.add_argument('--primes',type=int,nargs='*',default=[])
    args=parser.parse_args()
    result=group(args.t)
    result['frobenius']=[frobenius(args.t,p) for p in args.primes]
    print(json.dumps(result,indent=2))