"""Exact canonical-height termination bound for S3 genus-2 family rank(E)<=1.

For rational u=z²/m² and fixed q, x([2]P)=N(u)/D(u).
Sylvester adjugates certify |h(dup(u))-4h(u)|<=log(C4).
The rational S3 orbit and rank-one elliptic Mordell-Weil relation give
H(z)^18 <= m^18 * 16^15 * C4^5 for any rational nonbranch z.
This proves a global abscissa height upper bound but NOT a point list.
"""
import math,json,sys
from fractions import Fraction
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scan_s3 import roots


def floor_nth_root(n,k):
    if n<2:return n
    lo=0;hi=1<<((n.bit_length()+k-1)//k)
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**k<=n:lo=mid
        else:hi=mid
    return lo


def coeffs(q):
    sq=[sp.Rational(q)**2,sp.Rational(q+3,q-1)**2,sp.Rational(q-3,q+1)**2]
    s1=sum(sq)
    s2=sum(sq[i]*sq[j] for i in range(3) for j in range(i))
    s3=sp.prod(sq)
    a2,a4,a6=-s1,s2,-s3
    # ascending degree in u; homogenized degree 4 in (a,b).
    N=[a4*a4-4*a2*a6,-8*a6,-2*a4,sp.Rational(0),sp.Rational(1)]
    D=[sp.Rational(0),4*a6,4*a4,4*a2,sp.Rational(4)]
    # Caution: dehomogenized D degree 3; for homogeneous degree4
    # the correct ascending coefficient order is D=[4 a6,4 a4,4 a2,4,0].
    D=[4*a6,4*a4,4*a2,sp.Rational(4),sp.Rational(0)]
    den=sp.ilcm(*[int(x.q) for x in N+D])
    F=[int(x*den) for x in N]
    G=[int(x*den) for x in D]
    content=math.gcd(*[abs(x) for x in F+G])
    F=[v//content for v in F];G=[v//content for v in G]
    return F,G


def matrix(F,G):
    # sylvester multiplication from cubics times quartics -> forms of degree7
    m=sp.zeros(8,8)
    for i in range(4):
        for j in range(5):
            m[i+j,i]=F[j]
            m[i+j,4+i]=G[j]
    return m


def certify(q):
    F,G=coeffs(q)
    Mmat=matrix(F,G)
    det=int(Mmat.det(method='domain-ge'))
    assert det
    adj=Mmat.adjugate()
    assert Mmat*adj==sp.eye(8)*det
    sign=1 if det>0 else -1
    # col 0 gives M*b^7, col 7 gives M*a^7
    Be=[int(sign*v) for v in adj[:,0]]
    Ae=[int(sign*v) for v in adj[:,7]]
    primitive_gcd=math.gcd(abs(det),*[abs(v) for v in Ae+Be])
    Ae=[v//primitive_gcd for v in Ae]; Be=[v//primitive_gcd for v in Be]
    multiplier=abs(det)//primitive_gcd
    for c,j in [(Ae,7),(Be,0)]:
        prod=[sum(F[k-i]*c[i]+G[k-i]*c[4+i]
                  for i in range(4) if 0<=k-i<=4)
              for k in range(8)]
        assert prod==[multiplier if k==j else 0 for k in range(8)]
    cplus=max(sum(abs(x) for x in F),sum(abs(x) for x in G))
    cminus=max(sum(abs(x) for x in Ae),sum(abs(x) for x in Be))
    c4=max(cplus,cminus)
    m,rr=roots(q)
    bound=floor_nth_root(m**18*16**15*c4**5,18)
    return dict(q=q,m=m,roots=rr,numerator=F,denominator=G,
                resultant_abs=abs(det),common_bezout_multiplier=multiplier,bezout_for_a7=Ae,bezout_for_b7=Be,
                Cplus=cplus,Cminus=cminus,C4=c4,
                height_upper=bound)


def run(qlo=4,qhi=100):
    rows=[]
    for q in range(qlo,qhi+1):
        x=certify(q)
        rows.append(x)
        print('q',q,'H(z)<=',x['height_upper'],'C4-digit',len(str(x['C4'])),flush=True)
    out={'statement':'For each q and each nonzero rational twist A with rank E_q^A(Q)<=1, any rational z-coordinate on smooth C_q^A has H(z)<=height_upper.',
         'proof':'rank-one S3 orbit + exact duplication height distortion + two degree7 Sylvester adjugate identities',
         'rows':rows}
    Path(str(Path(__file__).resolve().parent/f'height_oracle_{qlo}_{qhi}.json')).write_text(json.dumps(out,indent=1)+'\n')
    return out

if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 13,int(sys.argv[2]) if len(sys.argv)>2 else 13)