#!/usr/bin/env python3
"""Independent certificate checker for all 3724 S3 twist rows (stdlib).

Does not import scan_s3.py, local_kummer.py or any source-CAS code.
Validates Kummer squareclasses, full local images and local constraints,
Selmer ranks, all 1061 full torsion arguments and 19 exceptional 3-cases.
"""
from fractions import Fraction
from math import gcd,isqrt,prod
from pathlib import Path
import json,sys,collections


def prime_divisors(n):
    n=abs(n);out=[]
    if n<1:raise AssertionError('n=0')
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d=3 if d==2 else d+2
    if n>1:out.append(n)
    return out


def parity_rank(vectors):
    B={}
    for n in vectors:
        v=int(n)
        while v:
            idx=(v&-v).bit_length()-1
            if idx not in B:B[idx]=v;break
            v^=B[idx]
    return len(B)


def square_class(v,p):
    frac=Fraction(v)
    assert frac
    num,den=frac.numerator,frac.denominator
    valuation=0
    while num%p==0:num//=p;valuation+=1
    while den%p==0:den//=p;valuation-=1
    unit=num*pow(den,-1,8 if p==2 else p)%(8 if p==2 else p)
    if p==2:
        assert unit in (1,3,5,7)
        return ((valuation&1)^(2*((unit in (3,7))))^(4*((unit in (3,5)))))
    return (valuation&1)^(2*(pow(unit,(p-1)//2,p)==p-1))


def local_point_x(x,es,p):
    t=[x-e for e in es]
    if x in es:
        i=es.index(x)
        t[i]=(x-es[(i+1)%3])*(x-es[(i+2)%3])
    else:
        assert square_class(prod(t),p)==0,('not a local point',x,es,p)
    k=3 if p==2 else 2
    return square_class(t[0],p)|(square_class(t[1],p)<<k)


def all_orthogonal(vs, bits):
    return [w for w in range(1<<bits) if all((w&v).bit_count()%2==0 for v in vs)]


def signed_class(n, gens):
    assert n
    sign=int(n<0); m=abs(int(n))
    for i,p in enumerate(gens[1:],1):
        while m%p==0:m//=p;sign^=1<<i
    assert isqrt(m)**2==m
    return sign


def cardinality_mod(es,p):
    acc=p+1
    for x in range(p):
        f=1
        for e in es:f=(f*(x-e))%p
        if f:
            acc += 1 if pow(f,(p-1)//2,p)==1 else -1
    return acc


def is_prime(p):
    if p<2:return False
    if p==2:return True
    if p%2==0:return False
    return all(p%d for d in range(3,isqrt(p)+1,2))


def is_square_fraction(fr):
    fr=Fraction(fr)
    return fr>=0 and isqrt(fr.numerator)**2==fr.numerator and isqrt(fr.denominator)**2==fr.denominator


def verify(record):
    q,A=record['q'],record['A']
    assert type(q) is int and 4<=q<=100
    assert type(A) is int and 2<=abs(A)<=2000
    assert all(abs(A)%(p*p) for p in prime_divisors(A))
    m=(q-1)//gcd(q-1,q+3)
    m=m*((q+1)//gcd(q+1,q-3))//gcd(m,(q+1)//gcd(q+1,q-3))
    roots=[m*q,m*(q+3)//(q-1),m*(q-3)//(q+1)]
    assert record['m']==m and list(record['roots'])==roots
    assert len(set(roots))==3 and all(r>0 for r in roots)
    es=[A*r*r for r in roots]
    ps={2}
    for i in range(3):
        for j in range(i):ps.update(prime_divisors(es[i]-es[j]))
    gens=[-1]+sorted(ps)
    assert record['generators']==gens
    n=len(gens);assert record['ambient_dimension']==2*n
    rows=[];assert [z['p'] for z in record['local_data']]==sorted(ps)
    for obj in record['local_data']:
        p=obj['p']; k=3 if p==2 else 2
        witnesses=[]
        for kind,xt,v in obj['witness']:
            if kind=='infinity':assert xt==0 and v==0
            else:
                if kind=='2torsion':assert xt in es
                elif kind=='local':xt=Fraction(xt);assert xt not in es
                else:raise AssertionError('invalid witness kind')
                assert local_point_x(xt,es,p)==v,(q,A,p,xt,v)
            witnesses.append(v)
        assert parity_rank(witnesses)==k
        orth=all_orthogonal(witnesses,2*k)
        assert len(orth)==2**k
        for phi in orth:
            row=0
            for i,g in enumerate(gens):
                c=square_class(g,p)
                row^=((phi&c).bit_count()%2)<<i
                row^=((phi&(c<<k)).bit_count()%2)<<(n+i)
            rows.append(row)
        assert parity_rank(obj['equations'])==k
        assert parity_rank(obj['equations']+rows[-len(orth):])==k
        # The dimension of local Kummer image E(Qp)/2E(Qp) is 3 at p=2,
        # 2 for every odd p; independent witnesses of that rank span all.
    lo,mid,_=sorted(es);x=Fraction(lo+mid,2)
    signs=(int(x<es[0]),int(x<es[1]))
    real_vectors=[0,signs[0]+2*signs[1]]
    real_eq=[]
    for phi in all_orthogonal(real_vectors,2):
        real_eq.append((phi&1)|(int(bool(phi&2))<<n))
    assert parity_rank(real_eq)==parity_rank(record['real_equations'])==1
    assert parity_rank(real_eq+record['real_equations'])==1
    rows+=real_eq
    d=2*n-parity_rank(rows)
    assert d==record['selmer_dimension']
    assert parity_rank(rows)==record['global_equation_rank']
    tors=[]
    for i,e in enumerate(es):
        vals=[e-r for r in es]
        vals[i]=(e-es[(i+1)%3])*(e-es[(i+2)%3])
        t=signed_class(vals[0],gens)|(signed_class(vals[1],gens)<<n)
        assert all((t&row).bit_count()%2==0 for row in rows)
        tors.append(t)
    assert tors==record['torsion_masks'] and parity_rank(tors)==2
    assert record['complete_six_points']==(d==2)
    if d>2:return
    cert=record['torsion_certificate']
    gg=0
    for p,num in cert['good_prime_orders']:
        assert p>2 and is_prime(p)
        assert all((es[i]-es[j])%p for i in range(3) for j in range(i))
        assert cardinality_mod(es,p)==num
        gg=gcd(gg,num)
    assert gg==cert['gcd'] and gg in (4,12)
    if gg==4:
        assert not cert['rational_order3']
        assert cert['three_division_irreducibility_prime'] is None
    else:
        # All Q-rational 3-torsion X must be a root of the fourth-degree
        # 3-division polynomial. Verify it splits into one rational root
        # and an irreducible cubic via a single prime with no cubic root.
        e0,e1,e2=es;S=e0+e1+e2
        a2=-S; a4=e0*e1+e0*e2+e1*e2; a6=-e0*e1*e2
        R=-3*A*m*m
        quart=(3,4*a2,6*a4,12*a6,4*a2*a6-a4*a4)
        assert sum(c*R**(4-i) for i,c in enumerate(quart))==0
        cubic=[3]
        for c in quart[1:4]:cubic.append(c+R*cubic[-1])
        assert -R*cubic[-1]==quart[-1]
        ell=cert['three_division_irreducibility_prime']
        assert is_prime(ell) and ell!=3
        assert all((cubic[0]*x**3+cubic[1]*x*x+cubic[2]*x+cubic[3])%ell
                    for x in range(ell))
        y2=prod(R-e for e in es)
        has3=y2>0 and isqrt(y2)**2==y2
        assert cert['rational_order3']==has3
        xquot=[Fraction(R,A)]
        for i,e in enumerate(es):
            j,k=[t for t in range(3) if t!=i]
            xquot.append((Fraction(e)+Fraction((e-es[j])*(e-es[k]),R-e))/A)
        assert [str(z) for z in xquot]==cert['torsion_quotient_ordinate_squares']
        assert all(not is_square_fraction(z) for z in xquot)
    # Rank zero from dim Sel2=dim E[2]; torsion completely bounded.
    # At rational z=0: y^2=-A(r1r2r3)^2, not a square as A is nontrivial
    # squarefree with |A|>1; at infinity: y^2=A, also not a square.
    # Every remaining elliptic torsion point has X/A either ri^2 or one
    # of the four nonsquare X-ordinates above. Therefore C(Q) is 6 branch.


def main(path):
    obj=json.loads(Path(path).read_text())
    cases=obj['records']
    assert len(cases)==3724 and obj['count']==3724
    seen=set();dims=collections.Counter();exc=0;complete=0;true3=0
    for i,case in enumerate(cases):
        key=(case['q'],case['A'])
        assert key not in seen
        seen.add(key)
        verify(case)
        dims[case['selmer_dimension']]+=1
        if case['complete_six_points']:
            complete+=1
            if case['torsion_certificate']['gcd']==12:
                exc+=1
                true3+=int(case['torsion_certificate']['rational_order3'])
    values=[a for a in range(2,81) if all(a%(p*p) for p in prime_divisors(a))]
    assert len(values)==49
    expected={(q,sign*a) for q in range(4,42) for a in values for sign in (1,-1)}
    assert seen==expected
    assert complete==1061 and exc==19 and true3==11
    assert dims=={2:1061,3:1691,4:807,5:156,6:9}
    print('INDEPENDENT PASS: 3724 source curves; 1061 complete six-point lists')
    print('dim Sel2',dict(dims))
    print('gcd12 exceptions',exc,'actual order-three cases',true3,
          'false rational-three inference',exc-true3)


if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 's3_census.json')