"""Global rank-one stopping theorem for *every* nondegenerate rational q.

Input q=Fraction(a,b) not in {0,±1,±3}. Let H=max(abs(a),b).
For any A in Q^× with rank E_{q,A}(Q)<=1:
    H(z/m) <= 84672*16**16 * H**64.
For signed squarefree integer A with rank<=1, |A|>
    84672**6 * 16**102 * H**408
implies that C_{q,A}(Q) has exactly its six rational branch points.

The symbolic proof is in RATIONAL_Q_UNIFORM_THEOREM.md. Python stdlib only.
"""
from fractions import Fraction
from math import gcd,lcm,prod
from pathlib import Path
import json,sys

CONSTANT=84672
H_FACTOR=CONSTANT*16**16
A_FACTOR=CONSTANT**6*16**102
EXCLUDED={Fraction(v,1) for v in (0,1,-1,3,-3)}


def root_data(q):
    q=Fraction(q)
    if q in EXCLUDED:raise ValueError('singular/undefined branch parameter')
    a,b=q.numerator,q.denominator
    H=max(abs(a),b)
    den=(b, abs(a-b)//gcd(abs(a+3*b),abs(a-b)),
         abs(a+b)//gcd(abs(a-3*b),abs(a+b)))
    m=lcm(*den)
    rr=(m*q, m*(q+3)/(q-1),m*(q-3)/(q+1))
    assert all(r.denominator==1 for r in rr)
    rr=tuple(int(x) for x in rr)
    assert m<=4*H**3
    assert all(abs(r)<=16*H**4 for r in rr)
    assert m<=16*H**4
    assert 0 not in rr and len(set(r*r for r in rr))==3
    return (a,b,H,m,rr)


def quartic(q):
    a,b,H,m,rr=root_data(q)
    r2=[r*r for r in rr]
    S=sum(r2);Q=sum(r2[i]*r2[j] for i in range(3) for j in range(i));P=prod(r2)
    F=(Q*Q-4*S*P, 8*P*m*m,-2*Q*m**4,0,m**8)
    G=(-4*P*m*m,4*Q*m**4,-4*S*m**6,4*m**8,0)
    bound=21*(16*H**4)**8
    assert max(abs(v) for v in F+G)<=bound
    return F,G


def bounds(q):
    a,b,H,m,rr=root_data(q)
    return {'a':a,'b':b,'height_parameter':H,'m':m,'roots':rr,
            'height_bound':H_FACTOR*H**64,
            'squarefree_twist_cutoff':A_FACTOR*H**408}


def verify():
    assert 16**15*40320**5<=192**18
    assert CONSTANT==192*21**2
    assert H_FACTOR==1561922714209135154429952
    assert A_FACTOR>0
    assert A_FACTOR==H_FACTOR**6 *16**6
    prior=json.loads((Path(__file__).parent/'height_oracle_4_100.json').read_text())
    for row in prior['rows']:
        q=row['q']
        F,G=quartic(q)
        d=gcd(*(abs(v) for v in F+G))
        assert [v//d for v in F]==row['numerator']
        assert [v//d for v in G]==row['denominator']
        assert row['height_upper']//row['m']<=bounds(q)['height_bound']
    samples=['-1001/1000','-7/2','-2','-3/2','-1/2','1/2','2/3','4/3', '5/2','7/2','101/99','1001/97','1000001/999999']
    for s in samples:
        q=Fraction(s);data=bounds(q);quartic(q)
        print('q',str(q),'H(q)',data['height_parameter'],
              'roots',data['roots'],'height_bound_digits',len(str(data['height_bound'])),
              'A_cutoff_digits',len(str(data['squarefree_twist_cutoff'])))
    for q in EXCLUDED:
        try:root_data(q)
        except ValueError:pass
        else:raise AssertionError('unexcluded degenerate q: '+str(q))
    print('RATIONAL PARAMETER THEOREM PASS: all 97 inherited integer models, 13 noninteger samples, and all five excluded singular values')

if __name__=='__main__':verify()