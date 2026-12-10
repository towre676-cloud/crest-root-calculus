"""Independent stdlib verification of all q=4..100 effective height certificates.

Does not import SymPy nor the height-certificate producer. Checks the
primitive quartics from rational roots, BOTH polynomial Bezout identities,
coefficient norms, and exact power bound with no floating point.
"""
import json,math,sys
from fractions import Fraction
from pathlib import Path


def floor_root(n,k):
    lo=0;hi=1<<((n.bit_length()+k-1)//k)
    while lo+1<hi:
        mid=(lo+hi)//2
        if pow(mid,k)<=n:lo=mid
        else:hi=mid
    return lo


def models(q):
    gcd=math.gcd
    den1=(q-1)//gcd(q+3,q-1)
    den2=(q+1)//gcd(q-3,q+1)
    m=math.lcm(den1,den2)
    roots=[m*q,m*(q+3)//(q-1),m*(q-3)//(q+1)]
    S=[Fraction(q*q),Fraction((q+3)**2,(q-1)**2),Fraction((q-3)**2,(q+1)**2)]
    s=sum(S);t=sum(S[i]*S[j] for i in range(3) for j in range(i));u=math.prod(S)
    a2,a4,a6=-s,t,-u
    F=[a4**2-4*a2*a6,-8*a6,-2*a4,Fraction(0),Fraction(1)]
    G=[4*a6,4*a4,4*a2,Fraction(4),Fraction(0)]
    den=math.lcm(*(v.denominator for v in F+G))
    F=[int(v*den) for v in F];G=[int(v*den) for v in G]
    gg=math.gcd(*(abs(z) for z in F+G))
    return m,roots,[z//gg for z in F],[z//gg for z in G]


def multiply_4_3(f,c):
    return [sum(f[i]*c[k-i] for i in range(5) if 0<=k-i<=3) for k in range(8)]


def verify(receipt):
    assert len(receipt['rows'])==97
    for j,r in enumerate(receipt['rows']):
        q=j+4
        assert q==r['q']
        m,roots,F,G=models(q)
        assert m==r['m'] and roots==r['roots']
        assert F==r['numerator'] and G==r['denominator']
        M=r['common_bezout_multiplier']
        assert type(M)==int and M>0
        for index,key in [(7,'bezout_for_a7'),(0,'bezout_for_b7')]:
            w=r[key]
            assert len(w)==8
            ft=multiply_4_3(F,w[:4]);gt=multiply_4_3(G,w[4:])
            assert [ft[k]+gt[k] for k in range(8)]==[M if k==index else 0 for k in range(8)]
        cp=max(sum(map(abs,F)),sum(map(abs,G)))
        cm=max(sum(map(abs,r[key])) for key in ('bezout_for_a7','bezout_for_b7'))
        assert (cp,cm,max(cp,cm))==(r['Cplus'],r['Cminus'],r['C4'])
        N=m**18*16**15*r['C4']**5
        B=r['height_upper']
        assert pow(B,18)<=N<pow(B+1,18)
    print('PASS',len(receipt['rows']),'independently reproduced Sylvester Bezout height certificates')

if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text())
    verify(data)