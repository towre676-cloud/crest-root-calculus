"""Certified p-adic ball arithmetic for local homogeneous contents (quadratic fields).
The retained pattern set is an upper set: uncertain squareclasses may be retained.
"""
from norm_local import Local
from rank_screen import *
from itertools import product

class Place:
    def __init__(self,q,d):
        self.q=q;self.d=d
        if q==2:
            if d%2==0:self.kind='ram';self.B=d;self.C=0
            elif d%8==5:self.kind='inert';self.B=(d-1)//4;self.C=1
            elif d%8==1:self.kind='split';self.B=self.C=0
            else:raise NotImplementedError((q,d))
        elif d%q==0:
            assert d==q;self.kind='ram';self.B=d;self.C=0
        elif pow(d%q,(q-1)//2,q)==1:self.kind='split';self.B=self.C=0
        else:self.kind='inert';self.B=d;self.C=0
        self.e=2 if self.kind=='ram' else 1;self.f=2 if self.kind=='inert' else 1
        self.digits=list(product(range(q),range(q if self.f==2 else 1)))
        self.one=(1,0);self.zero=(0,0);self.pi=(0,1) if self.e==2 else (q,0)
        self.prec=2*self.e+1 if q==2 else 1
        self.squares={self.reduce(self.mul(z,z),self.prec) for z in self.residues(self.prec) if self.v(z)==0}
    def add(self,x,y):return (x[0]+y[0],x[1]+y[1])
    def neg(self,x):return (-x[0],-x[1])
    def mul(self,x,y):
        a,b=x;c,d=y;return (a*c+self.B*b*d,a*d+b*c+self.C*b*d)
    def power(self,x,n):
        z=self.one
        for _ in range(n):z=self.mul(z,x)
        return z
    def v(self,z):
        a,b=z
        if self.kind=='split':assert b==0;return val(a,self.q)[0] if a else 10**9
        N=a*a+self.C*a*b-self.B*b*b
        if not N:assert z==self.zero;return 10**9
        return val(N,self.q)[0]//self.f
    def reduce(self,z,k):
        a,b=z
        if self.e==2:return (a%self.q**((k+1)//2),b%self.q**(k//2))
        return (a%self.q**k,b%self.q**k)
    def divpi(self,z,k):
        a,b=z
        if self.e==2:
            m=self.q**(k//2);assert a%m==b%m==0;a//=m;b//=m
            if k%2:assert a%self.q==0;a,b=b,a//self.q
            return a,b
        m=self.q**k;assert a%m==b%m==0;return a//m,b//m
    def residues(self,k):
        a=[self.zero]
        for j in range(k):a=[self.add(x,self.mul(self.power(self.pi,j),z)) for x in a for z in self.digits]
        return a
    def ball(self,z,k):return (self.reduce(z,k),k)
    def const(self,n,k):return self.ball((n,0),k)
    def ba(self,x,y):return self.ball(self.add(x[0],y[0]),min(x[1],y[1]))
    def bs(self,x,y):return self.ball(self.add(x[0],self.neg(y[0])),min(x[1],y[1]))
    def bm(self,x,y):
        k=min(x[1]+min(self.v(y[0]),y[1]),y[1]+min(self.v(x[0]),x[1]));return self.ball(self.mul(x[0],y[0]),k)
    def bc(self,n,x):
        if not n:return self.const(0,x[1]+32)
        return self.ball(self.mul((n,0),x[0]),x[1]+self.v((n,0)))
    def norm_pair(self,N,L):
        n=min(self.v(N[0]),N[1]);l=min(self.v(L[0]),L[1]);m=min(n,l)
        # Need at least one determined valuation, and both precision > common valuation.
        if min(N[1],L[1])<=m:return None
        return self.ball(self.divpi(N[0],m),N[1]-m),self.ball(self.divpi(L[0],m),L[1]-m),m
    def hp(self,N,L,co,degree):
        # Horner in N,L, exact integer coefficients, precision from balls.
        # use powers to avoid dividing when L is not a unit.
        a=[self.const(1,max(N[1],L[1])+32)];b=a.copy()
        for _ in range(degree):a.append(self.bm(a[-1],N));b.append(self.bm(b[-1],L))
        v=None
        for i,c in enumerate(co):
            if not c:continue
            z=self.bc(c,self.bm(a[i],b[degree-i]));v=z if v is None else self.ba(v,z)
        return v
    def nonsquare(self,F):
        w,k=F;m=self.v(w)
        if m>=k:return False
        if m%2:return True
        if k-m<self.prec:return False
        return self.reduce(self.divpi(w,m),self.prec) not in self.squares
    def smooth(self,N,L,E):
        if min(N[1],L[1])<1:return False
        n=self.reduce(N[0],1);l=self.reduce(L[0],1)
        if l==self.zero:return n!=self.zero
        # F'(X) and 4F(X) homogenized; need at least one nonzero in residue field.
        a=-sum(E);b=sum(E[i]*E[j] for i in range(3) for j in range(i));c=-prod(E)
        der=self.add(self.add(self.mul((3,0),self.mul(n,n)),self.mul((2*a,0),self.mul(n,l))),self.mul((b,0),self.mul(l,l)))
        F=self.mul((4,0),self.add(self.mul(self.mul(n,n),n),self.add(self.mul((a,0),self.mul(self.mul(n,n),l)),self.add(self.mul((b,0),self.mul(n,self.mul(l,l))),self.mul((c,0),self.mul(self.mul(l,l),l))))))
        return self.reduce(der,1)!=self.zero or self.reduce(F,1)!=self.zero
    def projection(self,A,Z,D,KN,E):
        N=self.bc(D,self.bm(A,self.bs(Z,A)));L=self.bm(Z,Z)
        u=self.norm_pair(N,L)
        if u is None:return None
        N,L,k=u
        for j in (3,2,2,2):
            a,b=KN[j];N,L=self.hp(N,L,a,j*j),self.hp(N,L,b,j*j)
            u=self.norm_pair(N,L)
            if u is None:return None
            N,L,h=u;k=j*j*k+h
        if not self.smooth(N,L,E):return None
        return k
    def patterns(self,s,c,local,maxdepth=30):
        stack=[(0,self.zero,0),(1,self.zero,1)];out=set();nodes=0;maxk=0
        while stack:
            ch,z,k=stack.pop();nodes+=1;maxk=max(k,maxk)
            if nodes%100000==0:print('progress',self.q,nodes,k,len(out),flush=True)
            assert k<=maxdepth,(self.q,z,k,len(out))
            if k:
                # constants precision larger than any possible ball evaluation needed
                v=self.ball(z,k);one=self.const(1,k+32)
                A,Z=(v,one) if ch==0 else (one,v)
                fs=[(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,-(s-1))]
                F=self.const(c,k+32)
                for a,b in fs:F=self.bm(F,self.ba(self.bc(a,A),self.bc(b,Z)))
                if self.nonsquare(F):continue
                vals=[]
                for i in range(3):
                    g=self.projection(A,Z,local.D,local.KN,local.E)
                    if g is None:break
                    vals.append(g);A,Z=Z,self.bs(Z,A)
                if len(vals)==3:out.add(tuple(vals));continue
            h=self.power(self.pi,k)
            stack.extend((ch,self.add(z,self.mul(h,w)),k+1) for w in self.digits)
        print('place',self.q,self.kind,'nodes',nodes,'depth',maxk,'patterns',len(out),flush=True)
        return dict(q=self.q,e=self.e,f=self.f,kind=self.kind,nodes=nodes,depth=maxk,patterns=sorted(out))

if __name__=='__main__':
    import sys,time
    s,d,c=map(int,sys.argv[1:4]) if len(sys.argv)>3 else (3,2,1)
    B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[s,d,c]);L=Local(B);out=[]
    for q in bounds(L.E)['primes']:
        T=Place(q,d)
        if len(sys.argv)>4 and q!=int(sys.argv[4]):continue
        out.append(T.patterns(s,c,L))
        json.dump(out,open(f'contents_{s}_{d}_{c}.json','w'),indent=2)
