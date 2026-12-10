#!/usr/bin/env python3
"""Exact rational 3-isogeny certificate from six split sextic branch points.

Precondition: y²=A ∏(z²-r_i²), three nonzero rational ri,
with recognition K=0 (some signed ordering). Output involves rational
coefficients only, no numerical j-matching or class-group assumptions.
"""
import argparse,json
from fractions import Fraction as F
from recognize_s3 import canonical_q_from_positive_roots,modular_t,fricke


def asnum(x): return str(x.numerator) if x.denominator == 1 else str(x)


def checked_curve_certificate(roots,A):
    rr=sorted([abs(F(r)) for r in roots],reverse=True)
    A=F(A)
    if A==0: raise ValueError('Nonzero twist required')
    p=canonical_q_from_positive_roots(rr)
    if p is None:
        raise ValueError('Roots do not have positive-q S3 cubic recognition')
    q,m=p
    S=sum(r*r for r in rr)
    Q=sum(rr[i]**2 * rr[j]**2 for i in range(3) for j in range(i))
    P=rr[0]**2*rr[1]**2*rr[2]**2
    ap=(-A*S, A*A*Q, -A**3*P)
    am=(A*Q, A*A*S*P, A**3*P*P)
    def psi3(coeff,r):
        a2,a4,a6=coeff
        return 3*r**4+4*a2*r**3+6*a4*r*r+12*a6*r+4*a2*a6-a4*a4
    def velu(coeff,r):
        a2,a4,a6=coeff
        h=r**3+a2*r*r+a4*r+a6
        v=2*(3*r*r+2*a2*r+a4)
        w=4*h+r*v
        return a2,a4-5*v,a6-4*a2*v-7*w
    rp=-3*A*m*m
    rm=A*P/(3*m*m)
    assert psi3(ap,rp)==0
    assert psi3(am,rm)==0
    b2,b4,b6=velu(ap,rp)
    dplus=A*(S+Q/(m*m))/3
    assert (m*m*(3*dplus+b2),
            m**4*(3*dplus*dplus+2*b2*dplus+b4),
            m**6*(dplus**3+b2*dplus*dplus+b4*dplus+b6))==am
    c2,c4,c6=velu(am,rm)
    dminus=-A*(3*m*m*S+Q/3)
    assert ((3*dminus+c2)/(3*m)**2,
            (3*dminus*dminus+2*c2*dminus+c4)/(3*m)**4,
            (dminus**3+c2*dminus*dminus+c4*dminus+c6)/(3*m)**6)==ap
    return {
        'input_roots':list(map(asnum,rr)), 'twist_A':asnum(A),
        'recognition':{'q':asnum(q),'m':asnum(m),'t':asnum(modular_t(q)),
                       'fricke_partner_q':asnum(fricke(q))},
        'symmetric_roots':{'S':asnum(S),'Q':asnum(Q),'P':asnum(P)},
        'Eplus_a2_a4_a6':[asnum(x) for x in ap],
        'Eminus_a2_a4_a6':[asnum(x) for x in am],
        'forward_three_kernel_x':asnum(rp),
        'forward_velu_shift':asnum(dplus),
        'forward_multiplier':asnum(m),
        'dual_three_kernel_x':asnum(rm),
        'dual_velu_shift':asnum(dminus),
        'dual_multiplier':asnum(3*m),
        'Galois_kernel_squareclasses':{
            'forward':asnum(-A*(q*q+3)),
            'dual':asnum(3*A*(q*q+3))},
        'all_fraction_identities_checked':True,
        'isogeny_degrees':[2,2,3,3],
        'square_to_Jacobian_degree':12,
        'Mordell_Weil_cokernel_exponent_bound':6,
        'note':'Structural only; numerical rank and complete point list not inferred',
    }

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('A');p.add_argument('roots',nargs=3)
    args=p.parse_args()
    print(json.dumps(checked_curve_certificate(args.roots,args.A),indent=2))