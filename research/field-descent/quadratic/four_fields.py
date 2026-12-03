"""Local projective coverage over the four biquadratic fields."""
from independent import *
from scan import kernel
import numpy as np
from functools import lru_cache

@lru_cache(None)
def K4(poly):
    K=p.bnfinit(p.Polrev(poly,v),1)
    assert p.bnfcertify(K)
    for I in K.bnf_get_gen():
        assert int(p.idealnorm(K,I))==2
    return K

def fast_affine(constraints,n):
    eq={}
    checks=[]
    for name,mat,allowed in constraints:
        rows=[m<<(j*n) for m in mat for j in range(5)]
        patterns=[sum(a<<(5*i) for i,a in enumerate(pattern)) for pattern in allowed]
        for mask,rhs in equations(patterns,len(rows)):
            insert(eq,reduce(xor,(rows[i] for i in bits(mask)),0),rhs)
        checks.append((rows,set(patterns)))
    free=[j for j in range(5*n) if j not in eq]
    origin=0
    vectors=[1<<j for j in free]
    for k in sorted(eq):
        a,b=eq[k]
        if ((a&origin).bit_count()%2)^b:origin|=1<<k
        for i,w in enumerate(vectors):
            if (a&w).bit_count()%2:vectors[i]|=1<<k
    def image(w,rows):
        return sum(((w&r).bit_count()%2)<<j for j,r in enumerate(rows))
    tests=[]
    for rows,allowed in checks:
        off=image(origin,rows)
        shifts=[image(w,rows) for w in vectors]
        if not any(shifts):
            assert off in allowed
            continue
        tables=[]
        for j in range(0,len(free),10):
            table=[0]
            for w in shifts[j:j+10]:table+=[x^w for x in table]
            tables.append(np.array(table,dtype=np.uint32))
        tests.append((off,tables,np.array(sorted(allowed),dtype=np.uint32)))
    tests.sort(key=lambda z:-len(z[2]))
    dim=len(free)
    if dim>28:return dim,None
    out=[]
    for base in range(0,1<<dim,1<<18):
        ids=np.arange(base,min(base+(1<<18),1<<dim),dtype=np.uint32)
        for off,tables,allowed in tests:
            a=np.full(len(ids),off,dtype=np.uint32)
            for i,t in enumerate(tables):a^=t[(ids>>(10*i))&1023]
            ids=ids[np.isin(a,allowed,kind='sort')]
        for k in ids:
            state=reduce(xor,(vectors[j] for j in bits(int(k))),origin)
            out.append(tuple((state>>(j*n))%2**n for j in range(5)))
        if len(out)>200000:return dim,None
    return dim,sorted(out)
def full(s,poly,c,bound=47):
    K=K4(poly)
    S=rational_support(s,c,-1)
    bad=[P for q in S for P in p.idealprimedec(K,q)]
    basis=[p.nfbasistoalg(K,p.nffactorback(K,g)) for g in p.bnfunits(K,bad)[0]]
    assert len(basis)==len(bad)+sum(map(int,K.nf_get_sign()))
    constraints=[]
    if K.nf_get_sign()[0]:
        signs=[list(map(int,p.nfeltsign(K,g))) for g in basis]
        assert set(sum(signs,[]))<={-1,1}
        linear=forms(s)
        roots=sorted(Q(-b,a) for a,b in linear)
        samples=[roots[0]-1]+[(a+b)/2 for a,b in zip(roots,roots[1:])]
        allowed=[]
        for t in samples:
            w=[int(a*t+b<0) for a,b in linear]
            if sum(w)%2==int(c<0):
                allowed.append((sum((w[i]^w[-1])<<i for i in range(5)),))
        for j in range(4):
            mat=(sum(int(vv[j]<0)<<i for i,vv in enumerate(signs)),)
            constraints.append((f'real{j}',mat,allowed))
    for q in S+[q for q in primes(bound) if q not in S]:
        for j,P in enumerate(p.idealprimedec(K,q)):
            if q not in S and q**int(P[3])>150:continue
            item=Place(K,P).constraint(s,c,basis)
            if item:constraints.append((f'{q}.{j}',*item))
    dim,paths=fast_affine(constraints,len(basis))
    return dict(s=s,field=poly,c=c,basis=[str(p.lift(a)) for a in basis],dim=dim,paths=paths)
