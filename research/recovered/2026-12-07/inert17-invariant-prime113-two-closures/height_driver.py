#!/usr/bin/env python3
"""Parameter-independent conditioned local content and norm-height isolation.
A branch residue, precision cap, or nonunique RHS is recorded as unresolved, never excluded.
"""
from campaign import *
from systems import forms as system_forms
from rank_screen import sqc
from fast_content import FastPlace
from sieve_norm import Sieve
from basis_witnesses import formal_witness,mod
from pathlib import Path

def qcode(n,p):
    a,b=sqc(n,p)
    return a+2*int(b%4==3)+4*int(b in (3,5)) if p==2 else a+2*int(b==-1)

class RationalCover:
    def __init__(self,C):
        self.C=C;self.forms=C.forms;self.basis=[-1,*C.bad];self.n=len(self.basis);self.EL=[prod(b for i,b in enumerate(self.basis) if h>>i&1) for h in range(1<<self.n)]
    @lru_cache(None)
    def patterns(self,ix,c,p):
        fs=[self.forms[i] for i in ix];out=set();prec=3 if p==2 else 1;h=qcode(c,p)
        stack=[(0,0,0),(1,0,1)]
        while stack:
            ch,z,k=stack.pop();A,B=(z,1) if ch==0 else (1,z);vs=[a*A+b*B for a,b in fs]
            unknown=[i for i,x in enumerate(vs) if not x or val(x,p)[0]+prec>k]
            if len(unknown)>1:
                assert k<20;stack.extend((ch,z+i*p**k,k+1) for i in range(p));continue
            cs=[0 if i in unknown else qcode(x,p) for i,x in enumerate(vs)];r=reduce(xor,cs,h)
            if unknown:cs[unknown[0]]=r
            elif r:continue
            out.add(tuple(x^cs[-1] for x in cs[:-1]))
        return out
    def constraints(self,ix,c):
        fs=[self.forms[i] for i in ix];roots=sorted(Q(-b,a) for a,b in fs);ss=[roots[0]-1,roots[-1]+1]+[(a+b)/2 for a,b in zip(roots,roots[1:])];P=set()
        for z in ss:
            v=[int(a*z+b<0) for a,b in fs]
            if sum(v)%2==int(c<0):P.add((sum((x^v[-1])<<i for i,x in enumerate(v[:-1])),))
        yield 'real',(1,),P
        for p in sorted(set(self.C.bad+prime_list(47))):
            width=3 if p==2 else 2
            yield p,transpose([qcode(a,p) for a in self.basis],width),{transpose(t,width) for t in self.patterns(ix,c,p)}
    def cover(self,c):
        paths,trace=solve(self.constraints(tuple(range(6)),c),n=self.n,width=5);rows=[]
        for path0 in paths:
            path=path0+(0,);win=None
            for ix in combinations(range(6),4):
                h=self.EL[reduce(xor,(path[i] for i in ix),0)];a,b=self.forms[ix[-1]];ls=[(u,a*t-b*u) for u,t in (self.forms[i] for i in ix[:-1])];L=a*h*prod(t for u,t in ls);E=tuple(-L*u//t for u,t in ls)
                if bounds(E)['rank_upper']==0 and tor4(E):win=dict(ix=ix,scale=h,roots=E);break
            rows.append(dict(path=path,witness=win))
        return rows,trace
    def possible(self,path,c,p,ch,z,k):
        A,B=(z,1) if ch==0 else (1,z);prec=3 if p==2 else 1;cs={i:qcode(w,p) for i,(a,b) in enumerate(self.forms) if (w:=a*A+b*B) and val(w,p)[0]+prec<=k}
        if cs:
            i,r=next(iter(cs.items()))
            if any(r^v!=qcode(self.EL[path[i]^path[j]],p) for j,v in cs.items()):return False
        return len(cs)<6 or reduce(xor,cs.values(),0)==qcode(c,p)
    def known(self,c,path):
        # Special reflection fixed orbits; only exact rational square checks count.
        for A,B in [(0,1),(1,1),(1,0),(2,1),(-1,1),(1,2)]:
            vs=[a*A+b*B for a,b in self.forms]
            if not all(vs) or sqrtq(c*prod(vs)) is None:continue
            p0=tuple(self.EL.index(sf(v*vs[-1])) for v in vs)
            if p0==tuple(path):yield A,B

def square_possible(key,h,q,ch,z,k):
    s,d,c=key;A,B=(z,1) if ch==0 else (1,z);prec=3 if q==2 else 1
    for (a,b),sc in zip([(-d,(2*s-1)**2),(s*s*d,-(s-2)**2),(-(s-1)**2*d,(s+1)**2)],h):
        v=a*A*A+b*B*B
        # A polynomial in the rational coordinate with integer coefficients:
        # variation has valuation >= k. Only reject when square class stable.
        if not v:continue
        n,u=val(v,q);m,w=val(sc,q)
        if n+prec>k:continue
        if (n-m)%2:return False
        v=u*pow(w,-1,q**prec)%q**prec
        if (v!=1 if q==2 else pow(v,(q-1)//2,q)!=1):return False
    return True

class Height:
    def __init__(self,C):
        self.C=C;self.key=C.key;self.L=Sieve(formal_witness(*C.key));assert self.L.basis['invertible'] and self.L.basis['smooth'];self.p=self.L.p
        for c in (C.c,sf(C.c*C.d)):
            from basis_witnesses import lower
            assert bounds(elliptic_roots(C.s,c))['rank_upper']==lower(C.s,c)['rank_lower']==1
        self.bad=bounds(self.L.E)['primes'];assert set(self.bad)<=set(C.bad)
        self.places=[P for P in C.places if P.q in self.bad]
        self.fast={};self.reflection_content_cache={}
    def coords(self,P,ch,z,k,reflection):
        v=P.ball((z,0),k*P.e);one=P.const(1,k*P.e+32)
        if not reflection:return (v,one) if ch==0 else (one,v)
        rt=P.ball(P.embed((0,1)),k*P.e+32 if P.kind!='split' else min(k+32,40))
        return (P.ba(one,P.bm(rt,v)),P.bc(2,one)) if ch==0 else (P.ba(v,rt),P.bc(2,v))
    def path_possible(self,P,path,ch,z,k,reflection):
        A,B=self.coords(P,ch,z,k,reflection);cs={}
        for i,(a,b) in enumerate(self.C.forms):
            v,n=P.ba(P.bc(a,A),P.bc(b,B))
            if P.v(v)+P.prec<=n:cs[i]=P.code(v)
        if cs:
            i,r=next(iter(cs.items()))
            if any(r^v!=P.maskcode(path[i]^path[j]) for j,v in cs.items()):return False
        return len(cs)<6 or reduce(xor,cs.values(),0)==P.maskcode(self.C.h)
    def content(self,P,possible,reflection,maxdepth=20,maxnodes=250000):
        if not reflection:
            try:
                return self.ball_content(P,possible,reflection,min(8,maxdepth),min(maxnodes,20000))
            except RuntimeError as e:
                if not (e.args and isinstance(e.args[0],tuple) and e.args[0][0]=='content cap'):raise
                print('Taylor fallback',self.key,P.q,P.which,flush=True)
                from rational_polynomial import PolynomialContents
                return PolynomialContents(self,self.fast[P.q,P.which]).content(P,possible,maxdepth,maxnodes)
        return self.ball_content(P,possible,reflection,maxdepth,maxnodes)
    def ball_content(self,P,possible,reflection,maxdepth=20,maxnodes=250000):
        if (P.q,P.which) not in self.fast:
            F=FastPlace(P.q,self.C.d);F.primitive_on_smooth(self.L);self.fast[P.q,P.which]=F
        F=self.fast[P.q,P.which]
        out=set();nodes=depth=0;stack=[(0,0,0),(1,0,1)]
        while stack:
            ch,z,k=stack.pop();nodes+=1;depth=max(k,depth)
            if not possible(P,ch,z,k):continue
            if k:
                A,B=self.coords(P,ch,z,k,reflection);pair=P.norm_pair(A,B)
                if pair is not None:
                    A,B,_=pair;vv=[]
                    for _ in range(3):
                        r=F.projection(A,B,self.L.D,self.L.KN,self.L.E)
                        if r is None:break
                        vv.append(r);A,B=B,F.bs(B,A)
                    if len(vv)==3:out.add(tuple(vv));continue
            if k>=maxdepth or nodes>=maxnodes:raise RuntimeError(('content cap',P.q,P.which,nodes,k))
            stack.extend((ch,z+i*P.q**k,k+1) for i in range(P.q))
        print('content',self.key,'reflect',reflection,P.q,P.which,len(out),nodes,depth,flush=True)
        return dict(q=P.q,e=P.e,f=P.f,which=P.which,patterns=sorted(out),nodes=nodes,depth=depth)
    def vcoord(self,ch,t,reflection):
        L=self.L
        if not reflection:return (t,0),ch
        if ch==0:return L.scale(pow(2,-1,L.M),(1,t)),0
        return L.mul((2*t,0),L.inv((t,1))),1
    def f(self,ch,t,reflection):
        v,chart=self.vcoord(ch,t,reflection);return self.L.fun(v,chart)
    def isolate(self,possible,reflection,contents=None):
        L=self.L;p=L.p
        P=contents if contents is not None else [self.content(P,possible,reflection) for P in self.places]
        if any(not j['patterns'] for j in P):return dict(contents=P,rhs=[],counts=[],survivors=[],unresolved=[])
        rhs=L.rhs(P)
        # Keep exact exponent-vector sets; different vectors can share log digits.
        cur=[(0,z) for z in range(p)]+[(1,0)];loc=next(P for P in self.C.places if P.q==p)
        cur=[(ch,z) for ch,z in cur if possible(loc,ch,z,1)]
        branch=[];initial=[]
        for ch,z in cur:
            v,chart=self.vcoord(ch,z,reflection);r=L.red(L.F(v,chart),p)
            if r==L.zero:branch.append((ch,z))
            elif r in L.roots:initial.append((ch,z))
        cur=initial;counts=[]
        for k in range(2,6):
            R={tuple(x%p**k for x in r) for r in rhs};left=[]
            for ch,z0 in cur:
                for j in range(p):
                    z=z0+j*p**(k-1)
                    if not possible(loc,ch,z,k):continue
                    if tuple(x%p**k for x in self.f(ch,z,reflection)) in R:left.append((ch,z))
            cur=left;counts.append(len(cur));print('height',self.key,reflection,k,len(cur),flush=True)
        isolated=[];unresolved=[]
        for ch,z in cur:
            v=self.f(ch,z,reflection);dif=tuple(a-b for a,b in zip(self.f(ch,z+p*p,reflection),v));assert all(a%(p*p)==0 for a in dif);D=tuple(a//(p*p)%p for a in dif)
            candidates=[r for r in rhs if tuple(a%p**2 for a in r)==tuple(a%p**2 for a in v)]
            # Require exactly one exact vector, not merely one modular RHS.
            exact=sum(len(rhs[r]) for r in candidates)
            rec=dict(chart=ch,residue=z,disc=z%p**2,derivative=D,rhs_candidates=exact)
            (isolated if any(D) and exact==1 else unresolved).append(rec)
        return dict(contents=P,rhs=[dict(value=r,vectors=v) for r,v in rhs.items()],counts=counts,branch_residues=branch,survivors=isolated,unresolved=unresolved)
    def reflection(self,path,h):
        # Reflection v -> 1-v permutes the branch forms by (01)(25)(34),
        # all with sign -1. Ratio signs cancel. It swaps projections 1,2
        # as homogeneous Kummer pairs, with no content contribution.
        perm=(1,0,5,4,3,2);reflected=tuple(path[i]^path[perm[-1]] for i in perm)
        hk=tuple(h);cache=self.reflection_content_cache.get((reflected,hk))
        if cache is not None:
            contents=[dict(p,patterns=sorted((a,c,b) for a,b,c in p['patterns']),method='reflection transport') for p in cache]
            print('transport local upper sets from reflected path',self.key,flush=True)
        else:contents=None
        r=self.isolate(lambda P,ch,z,k:square_possible(self.key,h,P.q,ch,z,k) and self.path_possible(P,path,ch,z,k,True),True,contents)
        self.reflection_content_cache[tuple(path),hk]=r['contents']
        return r
    def rational(self,R,c,path):
        return self.isolate(lambda P,ch,z,k:R.possible(path,c,P.q,ch,z,k),False)

if __name__=='__main__':
    key=tuple(map(int,sys.argv[1:4]));mode=sys.argv[4] if len(sys.argv)>4 else 'both';C=Campaign(*key);H=Height(C);out=dict(key=key)
    if mode in ('rational','both'):
        R=RationalCover(C);rows=[]
        for c in sorted({C.c,sf(C.c*C.d)}):
            cov,tr=R.cover(c);print('rational cover',key,c,len(cov),'open',sum(not r['witness'] for r in cov),flush=True)
            for r in cov:
                if r['witness']:continue
                path=r['path'];known=list(R.known(c,path));print('rational path',path,'known',known,flush=True)
                try:
                    rec=H.rational(R,c,path);rec['known']=known
                    p=H.p;M=p**5;points=[]
                    for A,B in known:
                        ch,z=(0,A*pow(B,-1,M)%M) if B%p else (1,B*pow(A,-1,M)%M);points.append((ch,z))
                    rec['closed']=not rec.get('branch_residues') and not rec['unresolved'] and set(points)=={(j['chart'],j['residue']) for j in rec['survivors']}
                    r['height']=rec
                except (AssertionError,RuntimeError,ValueError,KeyError) as e:r['blocker']=repr(e);print('BLOCKER',e,flush=True)
            rows.append(dict(c=c,cover=cov,trace=tr))
        out['rational']=rows
    if mode in ('reflection','both'):
        cov=json.load(open('cover_'+'_'.join(map(str,key))+'.json'));rs=[r for r in json.load(open('systems.json')) if tuple(r['key'])==key and r['status']=='locally_possible'];rows=[]
        for row in cov['rows']:
            if row['status']!='reflection' or list(REF) not in row['common']:continue
            for r in rs:
                if r['scales'] not in row['systems']:continue
                rec=dict(path=row['path'],scales=r['scales'])
                try:rec['height']=H.reflection(row['path'],r['scales'])
                except (AssertionError,RuntimeError,ValueError,KeyError) as e:rec['blocker']=repr(e);print('BLOCKER',e,flush=True)
                rows.append(rec)
        out['reflection']=rows
    fn='height_'+'_'.join(map(str,key))+'_'+mode+'.json';json.dump(out,open(fn,'w'),indent=2)
