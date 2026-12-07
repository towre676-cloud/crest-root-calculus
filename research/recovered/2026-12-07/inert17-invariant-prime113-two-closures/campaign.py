#!/usr/bin/env python3
"""Parameterized two-character cover, reflection, and rational square-system compiler.
All arithmetic exact; all local sets upper sets. Supported quadratic fields d=2,13.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from functools import lru_cache,reduce
from operator import xor
from math import gcd,prod,isqrt
import json,sys,time
from rank_screen import prime_factors,val,sf,bounds,elliptic_roots
from basis_witnesses import card
from content_local import Place
from real_cover import solve,transpose

IDENT=(1,0,0,1); REF=(1,-1,0,-1)
REFS={REF,(1,0,1,-1),(0,1,1,0)}
def qsf(x):
    x=Q(x);return sf(x.numerator*x.denominator)
def sqrtq(x):
    x=Q(x)
    if x<0:return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return Q(a,b) if a*a==x.numerator and b*b==x.denominator else None

def mm(A,B):
    a,b,c,d=A;h,k,l,m=B;return a*h+b*l,a*k+b*m,c*h+d*l,c*k+d*m
def normmat(M):
    g=gcd(*M);g*=1 if next(x for x in M if x)>0 else -1
    return tuple(x//g for x in M)

def prime_list(n):return [q for q in range(2,n+1) if prime_factors(q)==[q]]

class Field:
    def __init__(self,d):
        assert d in (2,13)
        self.d=d
        # Minkowski bound sqrt(discriminant)/2 < 2, so class number one.
        assert (8 if d==2 else 13)<16
        self.unit=(Q(1),Q(1)) if d==2 else (Q(3,2),Q(1,2))
        assert self.norm(self.unit)==-1
    def mul(self,x,y):return x[0]*y[0]+self.d*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    def norm(self,x):return x[0]**2-self.d*x[1]**2
    def signs(self,x):
        a,b=x
        if a*a>self.d*b*b:return 3 if a<0 else 0
        return 1 if b<0 else 2
    def rational_rep(self,x):
        a,b=x
        if not b:return qsf(a)
        n=sqrtq(self.norm(x))
        if n is None:return None
        if a+n==0:n=-n
        assert a+n
        return qsf(2*(a+n))
    def prime_gen(self,q):
        # For inert primes the rational prime generates the sole prime ideal;
        # ramified primes d use sqrt(d); norm-q elements distinguish split primes.
        if q==self.d:return [(Q(0),Q(1))]
        split=q!=2 and pow(self.d%q,(q-1)//2,q)==1
        if not split:return [(Q(q),Q(0))]
        den=1 if self.d==2 else 2
        for b in range(1,1000):
            for n in (q,-q):
                z=self.d*b*b+n*den*den
                if z<0:continue
                a=isqrt(z)
                if a*a!=z or (den==2 and (a-b)%2):continue
                v=(Q(a,den),Q(b,den));w=(v[0],-v[1]);assert abs(self.norm(v))==q
                # Distinct at the two embeddings mod q (norm q, q odd unramified).
                rt=next(r for r in range(q) if r*r%q==self.d%q)
                assert ((int(v[0]*den)+rt*int(v[1]*den))%q==0)!=((int(w[0]*den)+rt*int(w[1]*den))%q==0)
                return [v,w]
        raise ValueError(('prime generator search incomplete',q))

class Loc(Place):
    def __init__(self,q,field,forms,basis,which=0):
        super().__init__(q,field.d);self.field=field;self.forms=forms;self.which=which
        if self.kind=='split':
            rt=[r for r in range(q) if r*r%q==field.d%q][which];M=q
            for _ in range(39):rt+=((field.d-rt*rt)//M*pow(2*rt,-1,q)%q)*M;M*=q
            self.rt=rt;self.mod=M
        if q==2:
            us=[z for z in self.residues(self.prec) if self.v(z)==0]
            def canon(z):return min(self.reduce(self.mul(z,y),self.prec) for y in self.squares)
            reps={canon(self.one):0};j=0
            for z in us:
                z=canon(z)
                if z in reps:continue
                reps.update({canon(self.mul(z,y)):k|(1<<j) for y,k in list(reps.items())});j+=1
            self.uc={x:reps[canon(x)] for x in us};self.width=j+1;assert self.width==4
        else:self.width=2
        self.bcodes=[self.code(self.embed(x)) for x in basis]
    def embed(self,x):
        a,b=map(Q,x);q=self.q
        if q==2 and self.field.d==13:
            a,b=a-b,2*b;assert a.denominator==b.denominator==1;return int(a),int(b)
        M=q**40
        a=a.numerator*pow(a.denominator,-1,M)%M;b=b.numerator*pow(b.denominator,-1,M)%M
        if self.kind=='split':return (a+self.rt*b)%M,0
        return a,b
    def code(self,x):
        n=self.v(x);assert n<40,(self.q,n,x)
        u=self.reduce(self.divpi(x,n),self.prec)
        if self.q==2:return n%2+2*self.uc[u]
        return n%2+2*(u not in self.squares)
    def maskcode(self,h):return reduce(xor,(x for i,x in enumerate(self.bcodes) if h>>i&1),0)
    @lru_cache(None)
    def patterns(self,ix,hcode,parity=False):
        fs=[self.forms[i] for i in ix];m=len(fs)
        if parity:
            out=set()
            # Nearest branch form; primitive forms have unit coefficient, and
            # ord(other)=min(ord(nearest),ord(pairwise determinant)).
            for i,(a,b) in enumerate(fs):
                vs=[self.v((a*t-b*u,0)) if i!=j else 0 for j,(u,t) in enumerate(fs)]
                for n in range(max(vs)+3):
                    v=[n if i==j else min(n,w) for j,w in enumerate(vs)]
                    if (sum(v)+hcode)%2==0:out.add(tuple((x^v[-1])&1 for x in v[:-1]))
            return out
        stack=[(0,self.zero,0),(1,self.zero,1)];out=set()
        while stack:
            ch,z,n=stack.pop();A,B=(z,self.one) if ch==0 else (self.one,z)
            vs=[self.add(self.mul((a,0),A),self.mul((b,0),B)) for a,b in fs]
            unknown=[i for i,x in enumerate(vs) if self.v(x)+self.prec>n]
            if len(unknown)>1:
                assert n<30,(self.q,n);h=self.power(self.pi,n)
                stack.extend((ch,self.add(z,self.mul(h,w)),n+1) for w in self.digits);continue
            cs=[0 if i in unknown else self.code(x) for i,x in enumerate(vs)];r=reduce(xor,cs,hcode)
            if unknown:cs[unknown[0]]=r
            elif r:continue
            out.add(tuple(x^cs[-1] for x in cs[:-1]))
        return out

class Campaign:
    def __init__(self,s,d,c,bound=47):
        self.key=(s,d,c);self.s=s;self.d=d;self.c=c;self.F=Field(d)
        self.forms=[(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,-(s-1))]
        self.bad=sorted({2,*prime_factors(c*d),*(q for (a,b),(u,t) in combinations(self.forms,2) for q in prime_factors(a*t-b*u))})
        self.basis=[(Q(-1),Q(0)),self.F.unit]+[v for q in self.bad for v in self.F.prime_gen(q)]
        self.N=len(self.basis);self.EL=[reduce(self.F.mul,(b for i,b in enumerate(self.basis) if h>>i&1),(Q(1),Q(0))) for h in range(1<<self.N)]
        self.h=next(h for h,x in enumerate(self.EL) if sqrtq(self.F.norm(x)*c*c) is not None and self.F.rational_rep(x) in (qsf(c),qsf(c*d)))
        self.places=[]
        for q in sorted(set(self.bad+prime_list(bound))):
            # Only parity constraints at large bad residue fields; good ones omitted if large.
            f=1 if q==d or (q!=2 and pow(d%q,(q-1)//2,q)==1) else 2
            if q not in self.bad and q**f>150:continue
            L=Loc(q,self.F,self.forms,self.basis);self.places.append(L)
            if L.kind=='split':self.places.append(Loc(q,self.F,self.forms,self.basis,1))
        # Certify the actual squareclass of c by evaluating quotient c/representative.
        assert self.F.rational_rep(self.EL[self.h]) in (qsf(c),qsf(c*d))
    def real_patterns(self,ix,h):
        fs=[self.forms[i] for i in ix];roots=sorted(Q(-b,a) for a,b in fs)
        sample=[roots[0]-1,roots[-1]+1]+[(a+b)/2 for a,b in zip(roots,roots[1:])];out=[]
        for emb in (0,1):
            L=set()
            for x in sample:
                vs=[int(a*x+b<0) for a,b in fs]
                if sum(vs)%2==((h>>emb)&1):L.add(tuple(x^vs[-1] for x in vs[:-1]))
            out.append(L)
        return {tuple(a+2*b for a,b in zip(x,y)) for x,y in product(*out)}
    def constraints(self,ix,h,ps):
        ss=self.F.signs(self.EL[h]);yield 'real',transpose([self.F.signs(x) for x in self.basis],2),{transpose(t,2) for t in self.real_patterns(ix,ss)}
        for L in ps:
            par=L.q**L.f>150;width=1 if par else L.width
            R=L.patterns(ix,L.maskcode(h),par)
            yield (L.q,L.which),transpose(L.bcodes,width),{transpose(t,width) for t in R}
    @lru_cache(None)
    def quartic(self,ix,h):
        # All needed support primes included; at a large bad place use upper sets.
        rows,_=solve(self.constraints(ix,h,[L for L in self.places if L.q in self.bad]),n=self.N,width=3)
        return len(rows)
    def tor_upper(self,ix,h):
        a,b=self.forms[ix[-1]];ls=[(u,a*t-b*u) for u,t in (self.forms[i] for i in ix[:-1])]
        L=self.EL[h];L=(a*prod(t for u,t in ls)*L[0],a*prod(t for u,t in ls)*L[1]);roots=[(-u*L[0]/t,-u*L[1]/t) for u,t in ls]
        g=0;receipt=[]
        for P in self.places:
            if P.q in self.bad:continue
            r=[P.reduce(P.embed(x),1) for x in roots]
            if len(set(r))!=3:continue
            n=1
            for x in P.digits:
                y=P.one
                for e in r:y=P.mul(y,P.add(x,P.neg(e)))
                y=P.reduce(y,1);n+=1 if y==P.zero else 2 if y in P.squares else 0
            receipt.append([P.q,P.which,n]);g=gcd(g,n)
            if g==4:return g,receipt
        return g,receipt
    @lru_cache(None)
    def trace_options(self,ix,h):
        r=self.F.rational_rep(self.EL[h]);
        if r is None:return None
        a,b=self.forms[ix[-1]];ls=[(u,a*t-b*u) for u,t in (self.forms[i] for i in ix[:-1])]
        L=a*r*prod(t for u,t in ls);roots=tuple(-L*u//t for u,t in ls);assert all(-L*u%t==0 for u,t in ls)
        M=(0,L,a,b);inv=(b,-L,-a,0);ops=[];ranks=[]
        for d0 in (1,self.d):
            E=tuple(d0*t for t in roots);bd=bounds(E)['rank_upper'];ranks.append(bd)
            if bd==0 and tor4(E):
                for t in roots:
                    delta=prod(t-u for u in roots if u!=t)
                    op=normmat(mm(inv,mm((t,delta-t*t,1,-t),M)))
                    patt=tuple(sf(d0*(t-u)) if u!=t else sf(delta) for u in roots)
                    ops.append((d0,op,patt))
        return ranks,ops
    def run(self):
        s,d,c=self.key
        paths,trace=solve(self.constraints(tuple(range(6)),self.h,self.places),n=self.N,width=5)
        print('target',self.key,'support',self.bad,'basis',self.N,'paths',len(paths),flush=True)
        rows=[]
        for k,path0 in enumerate(paths):
            path=path0+(0,);win=None;opts=[]
            for ix in combinations(range(6),4):
                h=reduce(xor,(path[i] for i in ix),0);r=self.trace_options(ix,h)
                if r is None:continue
                ranks,ops=r
                if ranks==[0,0]:
                    g,rec=self.tor_upper(ix,h)
                    if g==4:win=dict(ix=ix,h=h,ranks=ranks,torsion=rec);break
                for d0 in (1,d):
                    valid=[(op,patt) for e,op,patt in ops if d0==e]
                    if not valid:continue
                    target=tuple(qsf(self.F.norm(self.EL[path[i]^path[ix[-1]]])) for i in ix[:-1]);good=sorted(set(op for op,patt in valid if target==patt));opts.append(dict(ix=ix,h=h,d0=d0,good=good,ranks=ranks))
            if win:rows.append(dict(path=path,status='rankzero',witness=win));continue
            # Nonrational four-form twists can still have rank zero over K.
            for ix in combinations(range(6),4):
                h=reduce(xor,(path[i] for i in ix),0)
                if self.quartic(ix,h)==4:
                    g,rec=self.tor_upper(ix,h)
                    if g==4:win=dict(ix=ix,h=h,local_upper=4,torsion=rec);break
            if win:rows.append(dict(path=path,status='rankzero',witness=win));continue
            common=set.intersection(*[set(x['good']) for x in opts]) if opts else set()
            status='trace_empty' if any(not x['good'] for x in opts) else ('compare' if opts and not common else 'reflection' if opts and common and common<=REFS else 'open')
            norms=[qsf(self.F.norm(self.EL[h])) for h in path]
            row=dict(path=path,status=status,common=sorted(common),options=opts,norms=norms)
            if status=='compare':row['comparison_candidates']=self.compare(opts)
            if status=='reflection' and REF in common:
                row['systems']=self.systems(norms)
            rows.append(row)
            print(' path',k,status,'common',sorted(common),'systems',row.get('systems'),flush=True)
        # A trace comparison is not an exclusion unless all candidate abscissae are checked.
        return dict(key=self.key,basis=[[str(z) for z in v] for v in self.basis],bad=self.bad,twist_mask=self.h,trace=trace,rows=rows)
    def compare(self,opts):
        # Every nonrational v satisfies all options simultaneously. Intersect by
        # equality of fractional linear transforms; solve degree <=2 over K.
        if not opts or any(not o['good'] for o in opts):return []
        out=set()
        for M in opts[0]['good']:
            other=next((o['good'] for o in opts[1:] if M not in o['good']),None)
            if other is None:raise ValueError('common transform')
            a,b,c,h=M
            for u,t,w,k in other:
                A=a*w-u*c;B=a*k+b*w-u*h-t*c;C=b*k-t*h
                assert A or B or C
                roots=[]
                if A:
                    D=B*B-4*A*C;v=sqrtq(D)
                    if v is not None:roots=[(Q(-B+sg*v,2*A),Q(0)) for sg in (-1,1)]
                    else:
                        v=sqrtq(Q(D,self.d))
                        if v is not None:roots=[(Q(-B,2*A),sg*v/(2*A)) for sg in (-1,1)]
                elif B:roots=[(Q(-C,B),Q(0))]
                for r,s in roots:
                    if not s:continue
                    if self.F.mul((r,-s),(c*r+h,c*s))!=(a*r+b,a*s):continue
                    out.add((str(r),str(s)))
        return sorted(out)
    def systems(self,norms):
        # trace-one reflection: v=(1+t sqrt(d))/2. Norms relative to last form.
        assert norms[0]==norms[1] and norms[2]==norms[5]==1 and norms[3]==norms[4],norms
        r0,r3=norms[0],norms[3];out=[]
        for eta in (1,self.d):
            hb=sf(self.c*r0*r3*eta);ha=sf(-r0*hb);hc=sf(-r3*hb)
            out.append((ha,hb,hc))
        return sorted(set(out))

@lru_cache(None)
def tor4(E):
    g=0
    for q in prime_list(97):
        if q==2 or len({x%q for x in E})<3:continue
        g=gcd(g,card(E,q))
        if g==4:return True
    return False

if __name__=='__main__':
    keys=[tuple(map(int,sys.argv[1:4]))] if len(sys.argv)>3 else [(3,2,1),(3,2,-2),(5,2,-2),(3,13,1),(5,13,-13),(7,13,1)]
    for key in keys:
        st=time.monotonic();out=Campaign(*key).run();out['seconds']=time.monotonic()-st
        fn='cover_'+'_'.join(map(str,key))+'.json';json.dump(out,open(fn,'w'),indent=2)
        from collections import Counter
        print('FINISHED',key,Counter(r['status'] for r in out['rows']),out['seconds'],flush=True)
