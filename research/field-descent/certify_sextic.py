"""Verify the order-three certificate directly from a sextic and field polynomial."""
import argparse,json,sys
from itertools import product
from math import comb,gcd
from pathlib import Path
from sympy import integer_nthroot
from rational import p,x
from orbit_height import height_factor
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'parallel-perspectivity'))
from survey import Field,subfield_rank

def certify(coefficients,field):
    if len(coefficients)!=7 or any(type(a) is not int for a in coefficients):
        raise ValueError('Supply seven integral sextic coefficients in ascending order.')
    F=p.Polrev(coefficients);u=x*(1-x);rho=1/(1-x)
    if F.poldegree()!=6 or p.gcd(F,F.deriv()).poldegree()>0:
        raise ValueError('A smooth sextic is required.')
    if F!=(1-x)**6*p.subst(F,x,rho):
        return dict(status='open',reason='The order-three identity fails in the input chart.')
    rem=F;cs=[p(0)]*4
    for i in (3,2,1,0):
        cs[i]=rem.polcoef(2*i)*(-1)**i
        rem-=cs[i]*u**i
    if rem:return dict(status='open',reason='Reflection about v=1/2 does not preserve the sextic in this chart.')
    cubic=p.Polrev(cs);d,c,b,a=cs
    K=Field(field);E=p.ellinit([0,b,0,c*a,d*a*a]);ranks=subfield_rank(K,E)
    base=dict(cubic=list(map(str,cs)),rank_terms=ranks)
    if ranks is None or sum(hi for _,hi in ranks)>1:
        return dict(base,status='open',reason='A rank upper bound of one is required.')
    h4=height_factor(cubic.deriv()**2-4*cubic*(b+2*a*x),4*a*cubic)
    h2=max(height_factor(q.numerator(),q.denominator()) for v in (x,rho,(x-1)/x) for q in [v*(1-v)])
    n=h2**15*h4**5
    lo,exact=integer_nthroot(n,18)
    return dict(base,status='height bounded',quadratic_height_factor=h2,duplication_height_factor=str(h4),
                absolute_abscissa_height_upper=int(lo)+(not exact))

def enumerate_points(coefficients,field,H):
    """Enumerate a proved absolute height ball in K by primitive minimal polynomials."""
    K=Field(field);f=K.p.Polrev(coefficients);affine=set()
    for d in range(1,K.degree+1):
        if K.degree%d:continue
        bound=H**d
        ranges=[range(-comb(d,i)*bound,comb(d,i)*bound+1) for i in range(d)]
        for lead in range(1,bound+1):
            for low in product(*ranges):
                coeff=[*low,lead]
                if gcd(*coeff)!=1:continue
                poly=K.p.Polrev(coeff)
                if not K.p.polisirreducible(poly):continue
                for v in K.roots(poly):
                    value=K.p.subst(f,K.x,v)
                    for w in K.roots(K.x**2-value):
                        affine.add((str(v.lift()),str(w.lift())))
    infinity=sorted(str(z.lift()) for z in K.roots(K.x**2-coefficients[-1]))
    return dict(affine_points=sorted(affine),infinity_w_over_v_cubed=infinity,total=len(affine)+len(infinity))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sextic',required=True,type=json.loads)
    ap.add_argument('--field',default=[0,1],type=json.loads)
    ap.add_argument('--enumerate',action='store_true',help='Exhaust the proved height ball. Cost grows rapidly with field degree and bound.')
    args=ap.parse_args();result=certify(args.sextic,args.field)
    if args.enumerate and result['status']=='height bounded':
        result.update(enumerate_points(args.sextic,args.field,result['absolute_abscissa_height_upper']),status='complete')
    print(json.dumps(result,indent=2))
