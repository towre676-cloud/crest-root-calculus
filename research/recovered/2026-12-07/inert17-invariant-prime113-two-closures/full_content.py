"""Full two-dimensional local content partitions; exact upper sets."""
from height_driver import *
from rational_polynomial import PolynomialContents, comb
class FullHeight(Height):
    def path_possible_full(self,P,path,ch,z,k):
        A,B=(z,P.one) if ch==0 else (P.one,z)
        cs={}
        for i,(a,b) in enumerate(self.C.forms):
            x=P.add(P.mul((a,0),A),P.mul((b,0),B))
            if P.v(x)+P.prec<=k:cs[i]=P.code(x)
        if cs:
            i,r=next(iter(cs.items()))
            if any(r^v!=P.maskcode(path[i]^path[j]) for j,v in cs.items()):return False
        return len(cs)<6 or reduce(xor,cs.values(),0)==P.maskcode(self.C.h)
    def content_full(self,P,path,maxdepth=18,maxnodes=300000):
        F=FastPlace(P.q,self.C.d);F.primitive_on_smooth(self.L)
        poly=PolynomialContents(self,F)
        def ev(f,z):
            r=F.zero
            for a in reversed(f):r=F.add(F.mul(r,z),(a,0))
            return r
        def stable(f,z,k,m):
            for j in range(1,min(len(f)-1,m//k)+1):
                if F.v(ev([comb(i,j)*f[i] for i in range(j,len(f))],z))+k*j<=m:return False
            return True
        def taylor(ch,i,z,k):
            for stage in range(5):
                n,d=poly.pair(ch,i,stage);N,D=ev(n,z),ev(d,z);m=min(F.v(N),F.v(D))
                if m>=10**9:raise ArithmeticError('simultaneous zero')
                if not stable(n,z,k,m) or not stable(d,z,k,m):return None
                N=F.reduce(F.divpi(N,m),1);D=F.reduce(F.divpi(D,m),1)
                if F.smooth((N,1),(D,1),self.L.E):return m*prod(j*j for j in (2,2,2,3)[stage:])
            return None
        out=set();nodes=0;depth=0;stack=[(0,P.zero,0,[None]*3),(1,P.zero,1,[None]*3)]; taylor_count=0
        while stack:
            ch,z,k,done=stack.pop();nodes+=1;depth=max(depth,k)
            if not self.path_possible_full(P,path,ch,z,k):continue
            done=done.copy()
            if k:
                Z=F.ball(z,k);one=F.const(1,k+32);A,B=(Z,one) if ch==0 else (one,Z)
                for i in range(3):
                    if done[i] is None:
                        r=F.projection(A,B,self.L.D,self.L.KN,self.L.E)
                        if r is None and k>=4:r=taylor(ch,i,z,k);taylor_count+=1
                        done[i]=r
                    A,B=B,F.bs(B,A)
                if all(r is not None for r in done):out.add(tuple(done));continue
            if k>=maxdepth or nodes>=maxnodes:raise RuntimeError(('content cap',self.key,P.q,P.which,nodes,k,len(out)))
            h=P.power(P.pi,k)
            stack.extend((ch,P.add(z,P.mul(h,w)),k+1,done) for w in P.digits)
        print('full content',self.key,P.q,P.which,len(out),nodes,depth,'Taylor',taylor_count,flush=True)
        return dict(q=P.q,e=P.e,f=P.f,which=P.which,patterns=sorted(out),nodes=nodes,depth=depth,taylor=taylor_count)
if __name__=='__main__':
    key=tuple(map(int,sys.argv[1:4]));C=Campaign(*key);H=FullHeight(C)
    cov=json.load(open('cover_'+'_'.join(map(str,key))+'.json'));rows=[r for r in cov['rows'] if r['status']=='open'];idx=int(sys.argv[4]) if len(sys.argv)>4 else 0;path=rows[idx]['path'];print('path',path,flush=True)
    res=[]
    for P in H.places:
        res.append(H.content_full(P,path));json.dump(dict(key=key,path=path,contents=res),open('full_content_'+'_'.join(map(str,key))+'_'+str(idx)+'.json','w'),indent=2)
    rhs=H.L.rhs(res);print('RHS',len(rhs),'exact',sum(map(len,rhs.values())),flush=True)
