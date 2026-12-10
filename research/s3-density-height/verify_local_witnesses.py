"""Independent stdlib replay of every local Kummer witness and its full span.
Does not import scan_s3, local_kummer, or the producer implementation.
"""
import json,math,sys
from fractions import Fraction
from pathlib import Path


def independent_class(v,p):
    x=Fraction(v)
    assert x
    a,b=x.numerator,x.denominator
    val=0
    while a%p==0:a//=p;val+=1
    while b%p==0:b//=p;val-=1
    mod=8 if p==2 else p
    unit=(a*pow(b,-1,mod))%mod
    if p==2:
        assert unit in (1,3,5,7)
        return (val%2) | ((unit in (3,7))*2) | ((unit in (3,5))*4)
    return (val%2) | ((pow(unit,(p-1)//2,p)==p-1)*2)


def independent_point(x,rr,p):
    x=Fraction(x)
    terms=[x-r for r in rr]
    if x in rr:
        i=rr.index(x)
        terms[i]=(x-rr[(i+1)%3])*(x-rr[(i+2)%3])
    else:
        assert independent_class(math.prod(terms),p)==0
    k=3 if p==2 else 2
    return independent_class(terms[0],p) | (independent_class(terms[1],p)<<k)


def rank_GF2(v):
    pivots={}
    for n in v:
        n=int(n)
        while n:
            j=(n & -n).bit_length()-1
            if j not in pivots:
                pivots[j]=n;break
            n^=pivots[j]
    return len(pivots)


def primes_dividing(n):
    n=abs(n);ans=[]
    i=2
    while i*i<=n:
        if n%i==0:
            ans.append(i)
            while n%i==0:n//=i
        i=3 if i==2 else i+2
    if n>1:ans.append(n)
    return ans


def run(path):
    data=json.loads(Path(path).read_text())
    allrows=data['rows'];covered=set()
    for r in allrows:
        q=r['q'];sgn=r['sign'];ell=r['place'];u=r['local_prime_unit']
        assert 4<=q<=100 and sgn in (-1,1) and ell>=2
        d1=(q-1)//math.gcd(q-1,q+3)
        d2=(q+1)//math.gcd(q+1,q-3)
        m=math.lcm(d1,d2)
        roots=[m*q,m*(q+3)//(q-1),m*(q-3)//(q+1)]
        es=[sgn*u*a*a for a in roots]
        assert es==r['elliptic_roots']
        assert (ell==2 and u in (1,3,5,7)) or (ell>2 and u%ell)
        if ell>2:
            char=r['local_sign_character']
            assert char in (0,1)
            assert (pow(u,(ell-1)//2,ell)==ell-1)==bool(char)
            k=(q,sgn,ell,char)
        else:k=(q,sgn,ell,u)
        assert k not in covered;covered.add(k)
        vectors=[]
        for kind,x,value in r['Kummer_witnesses']:
            if kind=='infinity':
                assert x==0 and value==0
            elif kind=='2torsion':
                assert x in es
                assert independent_point(x,es,ell)==value
            elif kind=='local':
                assert Fraction(x) not in es
                assert independent_point(Fraction(x),es,ell)==value
            else:raise AssertionError(kind)
            vectors.append(value)
        target=3 if ell==2 else 2
        assert rank_GF2(vectors)==r['image_dimension']==target,(q,sgn,ell,u)
    assert len(covered)==len(allrows)
    for q in range(4,101):
        m=math.lcm((q-1)//math.gcd(q-1,q+3),(q+1)//math.gcd(q+1,q-3))
        rr=(m*q,m*(q+3)//(q-1),m*(q-3)//(q+1))
        S=sorted(set(p for i in range(3) for j in range(i)
                     for p in primes_dividing(rr[i]*rr[i]-rr[j]*rr[j]) if p!=2))
        for sg in (1,-1):
            for u in (1,3,5,7):assert (q,sg,2,u) in covered
            for ell in S:
                for char in (0,1):assert (q,sg,ell,char) in covered
    print('INDEPENDENT PASS',len(allrows),'complete old-place local Kummer groups')

if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else str(Path(__file__).resolve().parent/'local_kummer_witnesses_4_100.json'))