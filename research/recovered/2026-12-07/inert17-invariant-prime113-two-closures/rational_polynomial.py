"""Exact Taylor-Gauss content partition for the rational parameter line.
Avoids loss of dependence in normalized pair interval arithmetic."""
from math import prod,comb
from functools import lru_cache
from rank_screen import val

def add(a,b):
    r=[0]*max(len(a),len(b))
    for i,x in enumerate(a):r[i]+=x
    for i,x in enumerate(b):r[i]+=x
    return r

def scl(k,a):return [k*x for x in a]
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:r[i+j]+=x*y
    return r

def ev(f,z):
    r=0
    for x in f[::-1]:r=r*z+x
    return r

def hom(f,g,N,L,j):
    n=j*j;A=[[1]];B=[[1]]
    for _ in range(n):A.append(mul(A[-1],N));B.append(mul(B[-1],L))
    def form(c):
        s=[0]
        for i,x in enumerate(c):
            if x:s=add(s,scl(x,mul(A[i],B[n-i])))
        return s
    return form(f),form(g)

def v(n,q):return val(n,q)[0] if n else 10**9

def stable(f,z,q,k,m):
    # Every nonconstant coefficient in f(z+q^k u) has valuation > m.
    # Terms of degree >= floor(m/k)+1 are automatic (integral coefficients).
    for j in range(1,min(len(f)-1,m//k)+1):
        a=ev([comb(i,j)*f[i] for i in range(j,len(f))],z)
        if v(a,q)+k*j<=m:return False
    return True

class PolynomialContents:
    def __init__(self,H,F):self.H=H;self.F=F
    @lru_cache(None)
    def pair(self,ch,i,stage):
        L=self.H.L
        if stage==0:
            A,B=([0,1],[1]) if ch==0 else ([1],[0,1])
            for _ in range(i):A,B=B,add(B,scl(-1,A))
            return scl(L.D,mul(A,add(B,scl(-1,A)))),mul(B,B)
        N,D=self.pair(ch,i,stage-1);j=(2,2,2,3)[stage-1]
        return hom(*L.KN[j],N,D,j)
    def project(self,ch,i,z,k):
        q=self.F.q;L=self.H.L
        for stage in range(5):
            N,D=self.pair(ch,i,stage);n,d=ev(N,z),ev(D,z);m=min(v(n,q),v(d,q))
            if m==10**9:raise ArithmeticError('simultaneous zero in multiplication pair')
            if not stable(N,z,q,k,m) or not stable(D,z,q,k,m):return None
            rn,rd=n//q**m%q,d//q**m%q
            if self.F.smooth(((rn,0),1),((rd,0),1),L.E):
                return m*self.F.e*prod(j*j for j in (2,2,2,3)[stage:])
        return None
    def content(self,P,possible,maxdepth=20,maxnodes=250000):
        out=set();nodes=depth=0;stack=[(0,0,0),(1,0,1)]
        while stack:
            ch,z,k=stack.pop();nodes+=1;depth=max(k,depth)
            if not possible(P,ch,z,k):continue
            if k:
                vv=[]
                for i in range(3):
                    r=self.project(ch,i,z,k)
                    if r is None:break
                    vv.append(r)
                if len(vv)==3:out.add(tuple(vv));continue
            if k>=maxdepth or nodes>=maxnodes:raise RuntimeError(('polynomial content cap',P.q,P.which,nodes,k))
            stack.extend((ch,z+i*P.q**k,k+1) for i in range(P.q))
        print('Taylor content',self.H.key,P.q,P.which,len(out),nodes,depth,flush=True)
        return dict(q=P.q,e=P.e,f=P.f,which=P.which,patterns=sorted(out),nodes=nodes,depth=depth,method='Taylor-Gauss')
