"""Norm height map at order-three fixed centres. Exact mod p^6 arithmetic.
Does not enumerate bad-prime content right-hand sides or prove complete point lists.
"""
from basis_witnesses import *
from itertools import product

class Local:
    def __init__(self,basis):
        self.basis=basis;self.s,self.d,self.c=basis['key'];self.p=basis['p'];self.M=self.p**6;self.D=-self.c*(self.s*(self.s-1))**2
        self.E=tuple(sorted(elliptic_roots(self.s,self.c)));self.a,self.b,self.cc=coeff(self.E)
        self.one=(1,0);self.zero=(0,0)
        self.roots={self.red(self.mul(z,z),self.p):z for z in product(range(self.p),repeat=2)}
        assert len(self.roots)==(self.p*self.p+1)//2
        a,b,c=self.a,self.b,self.cc;h=4*a*c-b*b
        # ascending polynomials, use simple convolution
        def conv(f,g):return [sum(f[i]*g[k-i] for i in range(len(f)) if 0<=k-i<len(g)) for k in range(len(f)+len(g)-1)]
        f=[c,b,a,1];psi=[h,12*c,6*b,4*a,3];r=[2*b*h-16*c*c,4*a*h-8*b*c,10*h,40*c,10*b,4*a,2]
        z=conv(psi,psi);w=conv(f,r)
        self.KN={2:([b*b-4*c*a,-8*c,-2*b,0,1],[4*c,4*b,4*a,4]),3:([v-4*u for v,u in zip([0]+z,w)],z)}
    def red(self,z,m):return tuple(a%m for a in z)
    def add(self,z,w):return self.red((z[0]+w[0],z[1]+w[1]),self.M)
    def sub(self,z,w):return self.red((z[0]-w[0],z[1]-w[1]),self.M)
    def scale(self,k,z):return self.red((k*z[0],k*z[1]),self.M)
    def mul(self,z,w):return self.red((z[0]*w[0]+self.d*z[1]*w[1],z[0]*w[1]+z[1]*w[0]),self.M)
    def norm(self,z):return (z[0]**2-self.d*z[1]**2)%self.M
    def inv(self,z):return self.scale(pow(self.norm(z),-1,self.M),(z[0],-z[1]))
    def power(self,z,n):
        r=self.one
        while n:
            if n&1:r=self.mul(r,z)
            z=self.mul(z,z);n//=2
        return r
    def mp(self,n):return mod(n,self.M)
    def times(self,N,L,j):
        e=j*j;n=[self.one];l=[self.one]
        for k in range(e):n.append(self.mul(n[-1],N));l.append(self.mul(l[-1],L))
        mon=[self.mul(n[i],l[e-i]) for i in range(e+1)]
        return [tuple(sum(z[k]*co for z,co in zip(mon,f))%self.M for k in (0,1)) for f in self.KN[j]]
    def images(self,v):
        A,Z=v,self.one
        for _ in range(3):
            N,L=self.scale(self.D,self.mul(A,self.sub(Z,A))),self.mul(Z,Z)
            for j in (3,2,2,2):N,L=self.times(N,L,j)
            yield N,L
            A,Z=Z,self.sub(Z,A)
    def qfrom(self,u):
        p=self.p;M=self.M
        z2=self.sub(u,self.scale(self.mp(Q(self.a,3)),self.mul(u,u)))
        assert self.red(z2,p*p)==self.zero
        w=tuple(i//(p*p) for i in z2);k=1
        if w==self.zero:root=self.zero
        else:
            if self.red(w,p)==self.zero:
                assert self.red(w,p*p)==self.zero;w=tuple(i//(p*p) for i in w);k=p
            root=self.roots[self.red(w,p)]
            for _ in range(2):root=self.scale(pow(2,-1,M),self.add(root,self.mul(w,self.inv(root))))
            root=self.scale(k,root)
        assert self.red(self.mul(root,root),p**4)==tuple(i//(p*p) for i in z2)
        U,V=self.basis['basis'];q=(U['height']*(root[0]*pow(U['log_over_p'],-1,M))**2+V['height']*(root[1]*pow(V['log_over_p'],-1,M))**2)%M
        z4=self.mul(z2,z2);G=self.mp(Q(-self.b,3))*z4[0]%M
        return (q+G)%p**5
    def fun(self,v):
        vals=[(logu(self.norm(N),self.p)-self.qfrom(self.mul(L,self.inv(N))))%self.p**5 for N,L in self.images(v)]
        return tuple((vals[i]-vals[0])%self.p**5 for i in (1,2))
    def centre(self):
        p=self.p;M=self.M;r=(-3*pow(self.d,-1,M))%M
        z=next(i for i in range(1,p) if i*i%p==r%p)
        for _ in range(3):z=(z+r*pow(z,-1,M))*pow(2,-1,M)%M
        assert z*z%M==r
        return self.scale(pow(2,-1,M),(1,z))
    def derivative(self):
        p=self.p;x=self.centre();zero=self.fun(x);assert zero==(0,0)
        h=p**3
        cs=[]
        for w in [(h,0),(0,h)]:
            y=self.fun(self.add(x,w));assert all(i%h==0 for i in y);cs.append([i//h%p for i in y])
        det=(cs[0][0]*cs[1][1]-cs[1][0]*cs[0][1])%p
        assert det or not any(i for c in cs for i in c), (self.basis['key'],cs)
        return dict(key=self.basis['key'],centre_mod_p=self.red(x,p),columns=cs,det_mod_p=det,locally_isometric=bool(det))

if __name__=='__main__':
    data=json.load(open('basis_results.json'));out=[]
    for b in data['norm_height_bases']:
        assert b['smooth'] and b['invertible'];r=Local(b).derivative();print(r,flush=True);out.append(r)
    json.dump(out,open('norm_local_results.json','w'),indent=2)
