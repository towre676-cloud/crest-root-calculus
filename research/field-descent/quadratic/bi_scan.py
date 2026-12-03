from four_fields import *
from finish import elliptic,quintic
from functools import lru_cache
from math import prod

def rational_subspace(K,bad,S,basis):
    U=p.bnfunits(K,bad)
    def code(z):
        t=p.bnfisunit(K,z,U)
        assert len(t)==len(basis)
        return sum((int(a)%2)<<i for i,a in enumerate(t))
    rows={}
    for j,z in enumerate(basis):
        mask=code(z)
        rhs=1<<j
        while mask:
            k=mask.bit_length()-1
            if k not in rows:
                rows[k]=(mask,rhs)
                break
            u,t=rows[k];mask^=u;rhs^=t
        assert mask
    table={0:1}
    for a in [-1]+S:
        mask=code(a)
        rhs=0
        while mask:
            u,t=rows[mask.bit_length()-1];mask^=u;rhs^=t
        if rhs not in table:table.update({b^rhs:k*a for b,k in table.items()})
    return table
@lru_cache(None)
def chars(poly):
    return [1]+sorted({int(p.nfdisc(t[0])) for t in p.nfsubfields(p.Polrev(poly,v),2)})
@lru_cache(None)
def rank4(poly,s,ix,r):
    E,roots,L=elliptic(s,ix,r)
    active=[]
    for d in chars(poly):
        T=E if d==1 else p.elltwist(E,d)
        if p.ellrootno(T)==-1 or p.ellrank(T)[1]:
            active.append(kernel(d))
    if active:return len(active),[]
    EK=p.ellinit(E[:5],K4(poly))
    size,orders,gens=p.elltors(EK)
    Xs=[]
    if int(size)>4:
        a,b=forms(s)[ix[0]]
        for values in product(*(range(int(n)) for n in orders)):
            point=p([0])
            for j,k in enumerate(values):point=p.elladd(EK,point,p.ellmul(EK,gens[j],k))
            if len(point)==1 or point[0] in roots:continue
            z=point[0]
            if L-(b+a*s)*z:Xs.append(str(p.lift(a*z/(L-(b+a*s)*z))))
    return 0,sorted(set(Xs))

def test(j):
    s,poly,c=j['s'],tuple(j['field']),j['c']
    K=K4(poly)
    S=rational_support(s,c,-1)
    bad=[P for q in S for P in p.idealprimedec(K,q)]
    basis=[p.Mod(p(g),p.Polrev(poly,v)) for g in j['basis']]
    table=rational_subspace(K,bad,S,basis)
    histogram=[0]*6
    witnesses=[]
    extra=set()
    for path in j['paths']:
        masks=path+[0]
        best=5
        for ix in combinations(range(6),4):
            k=reduce(xor,(masks[i] for i in ix))
            if k not in table:continue
            rank,xx=rank4(poly,s,ix,table[k])
            best=min(best,rank)
            if rank==0:
                extra.update(xx)
                witnesses.append((ix,table[k]))
                break
        histogram[best]+=1
        if best:break
    return histogram,sorted(extra),witnesses
