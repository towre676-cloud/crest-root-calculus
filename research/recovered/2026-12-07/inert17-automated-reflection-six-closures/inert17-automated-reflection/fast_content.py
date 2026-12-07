from content_local import *
from math import prod
class FastPlace(Place):
    def primitive_on_smooth(self,L):
        # enumerate smooth Kummer residues; include both projective charts
        q=self.q
        for N,H in [(v,self.one) for v in self.digits]+[(self.one,self.zero)]:
            if not self.smooth((N,1),(H,1),L.E):continue
            for j,(f,g) in L.KN.items():
                vals=[]
                for co in (f,g):
                    v=self.zero
                    for i,c in enumerate(co):v=self.add(v,self.mul((c,0),self.mul(self.power(N,i),self.power(H,j*j-i))))
                    vals.append(self.reduce(v,1))
                assert vals!=[self.zero,self.zero],(q,j,N,H)
                assert self.smooth((vals[0],1),(vals[1],1),L.E),(q,j,N,H,vals)
    def projection(self,A,Z,D,KN,E):
        N=self.bc(D,self.bm(A,self.bs(Z,A)));L=self.bm(Z,Z)
        u=self.norm_pair(N,L)
        if u is None:return None
        N,L,k=u
        order=(2,2,2,3)
        for i,j in enumerate(order):
            if self.smooth(N,L,E):return k*prod(t*t for t in order[i:])
            a,b=KN[j];N,L=self.hp(N,L,a,j*j),self.hp(N,L,b,j*j)
            u=self.norm_pair(N,L)
            if u is None:return None
            N,L,h=u;k=j*j*k+h
        if not self.smooth(N,L,E):return None
        return k
if __name__=='__main__':
    import sys,time
    s,d,c=map(int,sys.argv[1:4]);B=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[s,d,c]);L=Local(B);out=[]
    for q in bounds(L.E)['primes']:
        if len(sys.argv)>4 and q!=int(sys.argv[4]):continue
        T=FastPlace(q,d);T.primitive_on_smooth(L)
        r=T.patterns(s,c,L,maxdepth=8);out.append(r)
    json.dump(out,open(f'fast_contents_{s}_{d}_{c}_{sys.argv[4] if len(sys.argv)>4 else "all"}.json','w'),indent=2)
