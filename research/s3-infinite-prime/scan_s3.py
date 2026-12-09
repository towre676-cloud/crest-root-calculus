"""Freeze the complete S3 split-genus-two 2-Selmer survey, pure Python.

q=4,...,41 integer, A signed squarefree with 2<=|A|<=80. It records all
3724 local-image and Selmer computations, not just the positive outcomes.
"""
import json,math,sys
from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt
from collections import Counter
from local_kummer import (primes_of,local_class,image_2_kummer,
                          pivots,orthogonal,squarefree,sfmask)


def roots(q):
    m=math.lcm((q-1)//gcd(q+3,q-1),(q+1)//gcd(q-3,q+1))
    rr=(m*q,m*(q+3)//(q-1),m*(q-3)//(q+1))
    assert q>=4 and len(set(rr))==3 and all(x>0 for x in rr)
    return m,rr


def local_basis(es,p):
    vecs=[0]+[image_2_kummer(e,es,p) for e in es]
    witness=[['infinity',0,0]]+[['2torsion',int(e),int(v)] for e,v in zip(es,vecs[1:])]
    target=3 if p==2 else 2
    if len(pivots(vecs))==target:return vecs,witness
    cs=[Fraction(x) for x in range(-80,81)]
    for e in es:
        for s in range(-15,16):
            if not s:continue
            cs.append(Fraction(e+s))
            for k in range(1,7):
                cs.append(Fraction(e+s*p**k))
                cs.append(Fraction(e)+Fraction(s,p**k))
    for k in range(1,6):
        for s in range(-12,13):
            if s and s%p:cs.append(Fraction(s,p**k))
    for x in cs:
        if x in es:continue
        try:v=image_2_kummer(x,es,p)
        except ValueError:continue
        if len(pivots(vecs+[v]))>len(pivots(vecs)):
            vecs.append(v);witness.append(['local',str(x),int(v)])
            if len(pivots(vecs))==target:break
    assert len(pivots(vecs))==target,(es,p)
    return vecs,witness


def good_point_count(es,p):
    if p==2 or any((es[i]-es[j])%p==0 for i in range(3) for j in range(i)):
        return None
    return p+1+sum((0 if (s:=math.prod(x-e for e in es)%p)==0
                      else 1 if pow(s,(p-1)//2,p)==1 else -1) for x in range(p))


def odd_primes(limit):
    for p in range(3,limit+1,2):
        if all(p%d for d in range(3,isqrt(p)+1,2)):yield p


def torsion_cert(q,A,es):
    gg=0;checks=[]
    for p in odd_primes(200):
        n=good_point_count(es,p)
        if n is None:continue
        gg=gcd(gg,n);checks.append([p,n])
        if gg==4:break
    assert gg in (4,12),(q,A,gg)
    if gg==4:return {'good_prime_orders':checks,'gcd':gg,'rational_order3':False,
                    'three_division_irreducibility_prime':None,'torsion_quotient_ordinate_squares':[]}
    # A finite-field torsion gcd of 12 does not imply rational 3-torsion.
    # Prove no other rational 3-division x than the known S3 kernel.
    m,r=roots(q)
    R=-3*A*m*m
    S=sum(es);Q=sum(es[i]*es[j] for i in range(3) for j in range(i));P=math.prod(es)
    a2,a4,a6=-S,Q,-P
    # psi3(X)=3X^4+4a2X³+6a4X²+12a6X+4a2a6-a4²
    poly=[3,4*a2,6*a4,12*a6,4*a2*a6-a4*a4]
    assert sum(poly[i]*R**(4-i) for i in range(5))==0
    cubic=[3]
    for c in poly[1:4]:cubic.append(c-R*cubic[-1]*(-1) if False else c+(-R)*cubic[-1])
    # Divide descending by (X-R): b0=3,b1=c1+R*b0, ...
    cubic=[3]
    for c in poly[1:4]:cubic.append(c+R*cubic[-1])
    assert poly[-1]==-R*cubic[-1]
    prime=None
    for p in odd_primes(2000):
        if p==3:continue
        if all((cubic[0]*x*x*x+cubic[1]*x*x+cubic[2]*x+cubic[3])%p
               for x in range(p)):
            prime=p;break
    assert prime is not None,(q,A)
    # The only rational 3-torsion subgroup comes from x=R.
    y2=math.prod(R-e for e in es)
    has_three=y2>0 and isqrt(y2)**2==y2
    quotient_x=[Fraction(R,A)]
    for i,e in enumerate(es):
        j,k=[u for u in range(3) if u!=i]
        quotient_x.append((Fraction(e)+Fraction((e-es[j])*(e-es[k]),R-e))/A)
    square_flags=[]
    for x in quotient_x:
        square_flags.append(x>=0 and isqrt(x.numerator)**2==x.numerator
                            and isqrt(x.denominator)**2==x.denominator)
    assert not any(square_flags),('extra genus2 torsion lift',q,A,quotient_x)
    return {'good_prime_orders':checks,'gcd':gg,'rational_order3':has_three,
            'three_division_irreducibility_prime':prime,
            'torsion_quotient_ordinate_squares':[str(x) for x in quotient_x],
            'no_additional_square_quotient_x':True}


def scan(q,A):
    m,rr=roots(q);es=[A*r*r for r in rr]
    S=sorted({2}|{p for i in range(3) for j in range(i)
                  for p in primes_of(es[i]-es[j])})
    gens=[-1]+S;n=len(gens);rows=[];locals=[]
    for p in S:
        vecs,witness=local_basis(es,p)
        k=3 if p==2 else 2
        eq=[]
        for phi in orthogonal(vecs,2*k):
            row=0
            for j,g in enumerate(gens):
                c=local_class(g,p)
                row|=((phi&c).bit_count()&1)<<j
                row|=((phi&(c<<k)).bit_count()&1)<<(n+j)
            rows.append(row);eq.append(row)
        locals.append({'p':p,'witness':witness,'equations':eq})
    # E(R) / 2 E(R): single nonzero class, with all roots real.
    lo,mid,_=sorted(es);x=Fraction(lo+mid,2)
    rv=int(x<es[0])|(int(x<es[1])<<1)
    real=[]
    for phi in orthogonal([0,rv],2):
        row=int(bool(phi&1))|(int(bool(phi&2))<<n)
        rows.append(row);real.append(row)
    d=2*n-len(pivots(rows));assert d>=2
    torsion=[]
    for i,e in enumerate(es):
        vv=[e-x for x in es]
        vv[i]=(e-es[(i+1)%3])*(e-es[(i+2)%3])
        t=sfmask(vv[0],gens)|(sfmask(vv[1],gens)<<n)
        assert all((t&row).bit_count()%2==0 for row in rows)
        torsion.append(t)
    assert len(pivots(torsion))==2
    out={'q':q,'m':m,'roots':rr,'A':A,'generators':gens,
         'ambient_dimension':2*n,'selmer_dimension':d,
         'local_data':locals,'real_equations':real,
         'global_equation_rank':len(pivots(rows)),'torsion_masks':torsion}
    if d==2:
        out['torsion_certificate']=torsion_cert(q,A,es)
        out['complete_six_points']=True
    else:out['complete_six_points']=False
    return out


def run(path='s3_census.json'):
    records=[]
    for q in range(4,42):
        for a in range(2,81):
            if not squarefree(a):continue
            for A in (a,-a):records.append(scan(q,A))
    assert len(records)==3724
    dims=Counter(z['selmer_dimension'] for z in records)
    assert dict(dims)=={2:1061,3:1691,4:807,5:156,6:9},dict(dims)
    assert sum(z['complete_six_points'] for z in records)==1061
    exceptions=[z for z in records if z['complete_six_points'] and z['torsion_certificate']['gcd']==12]
    assert len(exceptions)==19,len(exceptions)
    result={'scope':'q integer 4..41; signed squarefree A with 2<=abs(A)<=80',
            'count':len(records),'dim_histogram':dict(dims),
            'completed_six_point_lists':1061,'gcd12_cases':len(exceptions),
            'records':records}
    Path(path).write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('PASS',result['count'],'Selmer ranks',dict(dims),'complete',1061,'gcd12',len(exceptions))

if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 's3_census.json')