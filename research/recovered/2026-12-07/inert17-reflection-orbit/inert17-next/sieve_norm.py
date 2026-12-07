from norm_local import *
from itertools import product
from collections import Counter
from math import prod
import time
class Sieve(Local):
    def images(self,v,ch=0):
        A,Z=(v,self.one) if ch==0 else (self.one,v)
        for _ in range(3):
            N,L=self.scale(self.D,self.mul(A,self.sub(Z,A))),self.mul(Z,Z)
            for j in (3,2,2,2):N,L=self.times(N,L,j)
            yield N,L
            A,Z=Z,self.sub(Z,A)
    def fun(self,v,ch=0):
        vals=[(logu(self.norm(N),self.p)-self.qfrom(self.mul(L,self.inv(N))))%self.p**5 for N,L in self.images(v,ch)]
        return tuple((vals[i]-vals[0])%self.p**5 for i in (1,2))
    def forms(self):
        s=self.s;return [(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,-(s-1))]
    def F(self,v,ch=0):
        A,Z=(v,self.one) if ch==0 else (self.one,v);r=(self.c,0)
        for a,b in self.forms():r=self.mul(r,self.add(self.scale(a,A),self.scale(b,Z)))
        return r
    def branch_v(self,w):
        v=(self.s,0);t=self.mul(w,w)
        for _ in range(4):
            factors=[self.add(self.scale(a,v),(b,0)) for a,b in self.forms()]
            df=self.zero
            for i,(a,b) in enumerate(self.forms()):
                r=(self.c*a,0)
                for j,g in enumerate(factors):
                    if i!=j:r=self.mul(r,g)
                df=self.add(df,r)
            v=self.sub(v,self.mul(self.sub(self.F(v),t),self.inv(df)))
        assert self.F(v)==t
        return v
    def rhs(self,P):
        exps=set();rhs={};p=self.p
        for pats in product(*(j['patterns'] for j in P)):
            v=tuple((k[1]-k[0],k[2]-k[0]) for k in pats);exps.add(v)
        for v in exps:
            r=tuple(sum(h[i]*j['f']*logu(j['q'],p) for h,j in zip(v,P))%p**5 for i in range(2));rhs.setdefault(r,[]).append(v)
        return rhs
    def nonbranch(self,rhs,maxlevel=5):
        p=self.p;digits=list(product(range(p),repeat=2));good=[(1,self.zero)] if self.red(self.F(self.zero,1),p) in self.roots and self.red(self.F(self.zero,1),p)!=self.zero else []
        branches=[]
        for v in digits:
            f=self.red(self.F(v),p)
            if f==self.zero:branches.append(v)
            elif f in self.roots:good.append((0,v))
        assert len(branches)==6
        print('nonbranch residue',len(good),flush=True)
        cur=good;counts=[];data=[]
        for k in range(2,maxlevel+1):
            mod=p**k;step=p**(k-1);R={tuple(x%mod for x in r) for r in rhs};left=[]
            if k==2:
                for ch,v in cur:
                    for w in digits:
                        z=self.add(v,self.scale(step,w));r=self.fun(z,ch)
                        if tuple(x%mod for x in r) in R:left.append((ch,z))
            else:
                for ch,v in cur:
                    y=self.fun(v,ch);A=self.fun(self.add(v,(step,0)),ch);B=self.fun(self.add(v,(0,step)),ch)
                    a=tuple(i-j for i,j in zip(A,y));b=tuple(i-j for i,j in zip(B,y));assert all(x%step==0 for x in a+b)
                    for i,j in digits:
                        r=tuple((u+i*e+j*f)%mod for u,e,f in zip(y,a,b))
                        if r in R:left.append((ch,self.add(v,(i*step,j*step))))
            counts.append(len(left));data.append(Counter((ch,self.red(v,p)) for ch,v in left));print('nonbranch level',k,len(left),len(data[-1]),flush=True)
            cur=left
        return counts,cur,[[(ch,list(v),n) for (ch,v),n in D.items()] for D in data]
    def branch(self,rhs,maxlevel=5):
        p=self.p;digits=list(product(range(p),repeat=2));a=self.fun((self.s,0));assert a in rhs
        print('branch rhs',a,'unique mod p^3',sum(all((x-y)%p**3==0 for x,y in zip(a,r)) for r in rhs),flush=True)
        # shallow branch w=p*unit. w precision k suffices to evaluate f at precision k,
        # because the v change is at least p^{k+1}, and the analytic remainder bound.
        cur=[self.scale(p,w) for w in digits if w!=self.zero];counts=[]
        for k in range(2,maxlevel+1):
            mod=p**k;R={tuple(x%mod for x in r) for r in rhs};left=[]
            for w in cur:
                v=self.branch_v(w);r=self.fun(v)
                if tuple(x%mod for x in r) in R:left.append(w)
            counts.append(len(left));print('shallow branch level',k,len(left),flush=True)
            if k==maxlevel or not left:break
            # linearized lifts in w at next step; function has integral derivative in w at nonzero w in pO.
            # could optimize later; explicit evaluation here.
            cur=[self.add(w,self.scale(p**k,h)) for w in left for h in digits]
            if len(cur)>200000:print('stopped at cap',len(cur),flush=True);break
        return counts
if __name__=='__main__':
    import sys
    s,d,c=map(int,sys.argv[1:4]) if len(sys.argv)>3 else (3,2,1)
    B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[s,d,c]);L=Sieve(B);p=L.p
    P=json.load(open(f'fast_contents_{s}_{d}_{c}_all.json'));P=[q for q in P for _ in range(2 if q['kind']=='split' else 1)]
    rhs=L.rhs(P);print('RHS',len(rhs),flush=True)
    t=time.monotonic();counts,cur,dist=L.nonbranch(rhs,4);print('seconds',time.monotonic()-t,flush=True)
    json.dump(dict(key=[s,d,c],rhs=[list(r) for r in sorted(rhs)],counts=counts,dist=dist,survivors=cur),open(f'sieve_{s}_{d}_{c}.json','w'),indent=2)
    L.branch(rhs,3)
