"""Independent squareclass and quartic descent over Q(sqrt(2)), target s=3,c=1.
Every local set is an upper set. No PARI required. Run with assertions enabled.
"""
from content_local import Place
from rank_screen import prime_factors,prod
from itertools import product,combinations
from functools import lru_cache,reduce
from operator import xor
from fractions import Fraction as Q
import json,math
S=3; d=2; c=1
FORMS=[(1,-S),(1,S-1),(S,-1),(S-1,-S),(S-1,1),(S,-(S-1))]
BASIS=[(-1,0),(1,1),(0,1),(3,0),(5,0),(3,1),(3,-1)]
N=len(BASIS)

def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def scl(a,x):return a*x[0],a*x[1]
def norm(x):return x[0]**2-2*x[1]**2
def elem(k):return reduce(mul,(b for i,b in enumerate(BASIS) if k>>i&1),(1,0))
EL=[elem(i) for i in range(1<<N)]
def signs(x):
    a,b=x
    if a*a>2*b*b:return 3 if a<0 else 0
    return 1 if b<0 else 2

def squaremod_root(q,n,root):
    v=root;M=q
    for _ in range(n-1):
        v+=((2-v*v)//M*pow(2*v,-1,q)%q)*M;M*=q
    assert (v*v-2)%M==0
    return v,M
class Loc(Place):
    def __init__(self,q,which=0):
        super().__init__(q,2);self.which=which
        if self.kind=='split':self.rt,self.mod=squaremod_root(q,10,[i for i in range(q) if i*i%q==2%q][which])
        reps={self.one:0};reduc=lambda a:self.reduce(a,self.prec)
        us=[x for x in self.residues(self.prec) if self.v(x)==0]
        def canon(x):return min(reduc(self.mul(x,y)) for y in self.squares)
        reps={canon(self.one):0};j=0
        for x in us:
            z=canon(x)
            if z in reps:continue
            reps.update({canon(self.mul(z,y)):k|(1<<j) for y,k in list(reps.items())});j+=1
        self.width=j+1;self.uc={x:reps[canon(x)] for x in us}
        assert self.width==(4 if q==2 else 2)
        self.bcodes=[self.code(self.embed(x)) for x in BASIS];self.codes=[reduce(xor,(h for i,h in enumerate(self.bcodes) if k>>i&1),0) for k in range(1<<N)]
    def embed(self,x):
        if self.kind=='split':
            z=(x[0]+self.rt*x[1])%self.mod;assert z or x==(0,0);return z,0
        return x
    def code(self,x):
        n=self.v(x);assert n<10**8
        u=self.reduce(self.divpi(x,n),self.prec);return n%2+2*self.uc[u]
    @lru_cache(None)
    def patterns(self,ix,hcode):
        fs=[FORMS[i] for i in ix];m=len(fs);stack=[(0,self.zero,0),(1,self.zero,1)];result=set()
        while stack:
            ch,z,n=stack.pop();A,B=(z,self.one) if ch==0 else (self.one,z)
            vals=[self.add(self.mul((a,0),A),self.mul((b,0),B)) for a,b in fs]
            unknown=[i for i,x in enumerate(vals) if self.v(x)+self.prec>n]
            if len(unknown)>1:
                assert n<20,(self.q,n);h=self.power(self.pi,n)
                stack.extend((ch,self.add(z,self.mul(h,w)),n+1) for w in self.digits);continue
            cs=[0 if i in unknown else self.code(x) for i,x in enumerate(vals)];r=reduce(xor,cs,hcode)
            if unknown:cs[unknown[0]]=r
            elif r:continue
            result.add(tuple(x^cs[-1] for x in cs[:-1]))
        return result

def bits(k):return [i for i in range(k.bit_length()) if k>>i&1]
def transpose(data,n):return tuple(sum(((x>>j)&1)<<i for i,x in enumerate(data)) for j in range(n))
def real_patterns(ix,h):
    fs=[FORMS[i] for i in ix];roots=sorted(Q(-b,a) for a,b in fs)
    sample=[roots[0]-1,roots[-1]+1]+[(a+b)/2 for a,b in zip(roots,roots[1:])];out=[]
    for emb in (0,1):
        L=set()
        for x in sample:
            vals=[int(a*x+b<0) for a,b in fs]
            if sum(vals)%2==((h>>emb)&1):L.add(tuple(x^vals[-1] for x in vals[:-1]))
        out.append(L)
    return {tuple(a+2*b for a,b in zip(x,y)) for x,y in product(*out)}

def constraints(ix,h,places):
    R=real_patterns(ix,signs(EL[h]));yield 'real',transpose([signs(x) for x in BASIS],2),{transpose(t,2) for t in R}
    for L in places:
        R=L.patterns(ix,L.codes[h]);yield (L.q,L.which),transpose(L.bcodes,L.width),{transpose(t,L.width) for t in R}

def solve(cons,n=N,width=5):
    # Incremental linear-image join; row coefficients map global squareclass masks to local bits.
    states=[()];base={};trace=[];cons=list(cons)
    while cons:
        opts=[];k=len(base)
        for idx,(name,mat,allowed) in enumerate(cons):
            trial=base.copy();piv=[];rel=[]
            for j,r0 in enumerate(mat):
                r=r0;e=1<<(k+j)
                while r:
                    u=r.bit_length()-1
                    if u not in trial:trial[u]=(r,e);piv.append(j);break
                    s,f=trial[u];r^=s;e^=f
                if not r:rel.append(e)
            left=[bits(e&((1<<k)-1)) for e in rel];right=[bits(e>>k) for e in rel]
            def project(s,inds):return tuple(reduce(xor,(s[i] for i in row),0) for row in inds)
            buckets={}
            for a in allowed:buckets.setdefault(project(a,right),[]).append(tuple(a[i] for i in piv))
            est=sum(len(buckets.get(project(s,left),())) for s in states[:200])/min(len(states),200)
            score=est**(1/max(1,len(piv))) if est!=1 or piv else 1.01
            opts.append((score,idx,left,buckets,piv))
        _,idx,left,buckets,piv=min(opts,key=lambda x:x[0]);name,mat,allowed=cons.pop(idx)
        states=[s+t for s in states for t in buckets.get(tuple(reduce(xor,(s[i] for i in row),0) for row in left),())]
        for j in piv:
            r=mat[j];e=1<<len(base)
            while r:
                u=r.bit_length()-1
                if u not in base:base[u]=(r,e);break
                a,b=base[u];r^=a;e^=b
            assert r
        trace.append([name,len(allowed),len(base),len(states)]);assert len(states)<1000000
        if not states:return [],trace
    assert len(base)==n
    out=[]
    for state in states:
        data=[]
        for i in range(n):
            r,e=base[i];data.append(reduce(xor,(data[k] for k in bits(r^(1<<i))),reduce(xor,(state[k] for k in bits(e)),0)))
        out.append(transpose(data,width))
    return sorted(out),trace

def places(bound=47):
    out=[]
    for q in range(2,bound+1):
        if prime_factors(q)!=[q]:continue
        L=Loc(q);out.append(L) if q in (2,3,5,7) or q**L.f<=150 else None
        if L.kind=='split':out.append(Loc(q,1))
    return out

# For a four-form cover three ratios against the last form are the three ordered
# Kummer coordinates up to fixed nonzero translations. Their sum is fixed by
# h and the determinant constants (or simply by h for these ratios).
# Each pair therefore determines the third; upper count from all local conditions.
@lru_cache(None)
def quartic(ix,h):
    cons=list(constraints(ix,h,BAD));rows,trace=solve(cons,width=3)
    return len(rows),trace

def torsion_order_upper(ix,h):
    # anchor last to match the quartic ratios; cubic roots from the usual substitution
    a,b=FORMS[ix[-1]];terms=[(u,a*t-b*u) for u,t in (FORMS[i] for i in ix[:-1])];assert all(z for u,z in terms)
    L=scl(a*prod(t for u,t in terms),EL[h]);roots=[scl(-u,L) for u,t in terms];roots=[(x//t,y//t) for (x,y),(u,t) in zip(roots,terms)]
    g=0;receipts=[]
    for P in GOOD:
        r=[P.reduce(P.embed(x),1) for x in roots]
        if len(set(r))!=3:continue
        card=1
        for x in P.digits:
            y=P.one
            for e in r:y=P.mul(y,P.add(x,P.neg(e)))
            y=P.reduce(y,1);card+=1 if y==P.zero else 2 if y in P.squares else 0
        receipts.append([P.q,P.which,card]);g=math.gcd(g,card)
        if g==4:return g,receipts
    return g,receipts
if __name__=='__main__':
    ALL=places();BAD=[p for p in ALL if p.q in (2,3,5,7)];GOOD=[p for p in ALL if p.q not in (2,3,5,7)]
    paths,trace=solve(constraints(tuple(range(6)),0,ALL));print('paths',len(paths),'trace',trace,flush=True);assert len(paths)==15
    res=[]
    for k,path in enumerate(paths):
        path=path+(0,);best=100000;win=None
        for ix in combinations(range(6),4):
            h=reduce(xor,(path[i] for i in ix),0);n,_=quartic(ix,h);best=min(best,n)
            if n==4:
                g,rec=torsion_order_upper(ix,h)
                if g==4:win=dict(ix=ix,h=h,local_upper=n,torsion_reductions=rec);break
        print(k,path,'best',best,'win',win,flush=True);res.append(dict(path=path,best=best,witness=win))
    json.dump(dict(paths=res,trace=trace,basis=BASIS),open('cover_3_2_1.json','w'),indent=2)
