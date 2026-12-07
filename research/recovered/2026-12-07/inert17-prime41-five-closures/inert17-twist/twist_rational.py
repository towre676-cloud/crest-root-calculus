"""Reprove rational-abscissa completeness independently from the source catalogue."""
from rational_cover_check import *
from fast_content import FastPlace
from sieve_norm import Sieve
from basis_witnesses import logu
from itertools import product
from math import gcd
import json

def path_possible(path,c,q,ch,z,k):
    A,B=(z,1) if ch==0 else (1,z)
    prec=3 if q==2 else 1
    cs={i:code(w,q) for i,(a,b) in enumerate(FORMS) if (w:=a*A+b*B) and val(w,q)[0]+prec<=k}
    if cs:
        i,r=next(iter(cs.items()))
        if any((r^v)!=code(EL[path[i]^path[j]],q) for j,v in cs.items()):return False
    return len(cs)<6 or reduce(xor,cs.values(),0)==code(c,q)

def content(q,path,L):
    F=FastPlace(q,2);F.primitive_on_smooth(L)
    out=set();nodes=0;depth=0
    stack=[(0,0,0),(1,0,1)]
    while stack:
        ch,z,k=stack.pop();nodes+=1;depth=max(k,depth)
        if not path_possible(path,-1,q,ch,z,k):continue
        if k:
            w=F.ball((z,0),F.e*k);one=F.const(1,F.e*k+32);A,B=(w,one) if ch==0 else (one,w)
            vv=[]
            for _ in range(3):
                r=F.projection(A,B,L.D,L.KN,L.E)
                if r is None:break
                vv.append(r);A,B=B,F.bs(B,A)
            if len(vv)==3:out.add(tuple(vv));continue
        assert k<15,(q,z,k)
        stack.extend((ch,z+i*q**k,k+1) for i in range(q))
    print('rational content',q,nodes,depth,sorted(out),flush=True)
    return dict(q=q,e=F.e,f=F.f,kind=F.kind,patterns=sorted(out),nodes=nodes,depth=depth)

if __name__=='__main__':
    # independently re-screen both rational twists, using rank-zero four-form covers.
    out={};left={}
    for c in (-1,-2):
        ps=cover(c);rows=[];left[c]=[]
        for path in ps:
            win=None
            for ix in combinations(range(6),4):
                h=EL[reduce(xor,(path[i] for i in ix),0)];E,r=quartic(ix,h)
                if r:continue
                try:tor=torsion_certificate(E)
                except AssertionError:continue
                win=dict(indices=ix,scale=h,roots=E,rank_upper=r,reductions=tor);break
            if win is None:left[c].append(path)
            rows.append(dict(path=path,witness=win))
        out[c]=rows
    assert not left[-2]
    known={}
    for A,B in [(2,1),(-1,1),(1,2)]:
        v=[a*A+b*B for a,b in FORMS];assert -prod(v)>0 and isqrt(-prod(v))**2==-prod(v)
        path=tuple(EL.index(sf(w*v[-1])) for w in v);known[path]=(A,B)
    assert set(known)==set(left[-1])
    L=Sieve(next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,-2]));p=L.p
    cert=[]
    for path in left[-1]:
        # all four bad rational primes, with separate copies at the split prime 7
        P=[content(q,path,L) for q in (2,3,5,7)];rhs=L.rhs(P+[P[-1]])
        print('rhs',len(rhs),sorted(rhs),flush=True)
        cur=[(0,z) for z in range(p) if path_possible(path,-1,p,0,z,1)]+([(1,0)] if path_possible(path,-1,p,1,0,1) else [])
        print('residue upper set',cur,flush=True)
        # At any surviving rational branch residue, handle separately; in this instance none.
        assert all(L.red(L.F((z,0),ch),p)!=L.zero for ch,z in cur)
        counts=[]
        for k in range(2,6):
            nxt=[];M=p**k;R={tuple(r%M for r in v) for v in rhs}
            for ch,z0 in cur:
                for j in range(p):
                    z=z0+j*p**(k-1)
                    if not path_possible(path,-1,p,ch,z,k):continue
                    if L.red(L.F((z,0),ch),p) not in L.roots:continue
                    if tuple(r%M for r in L.fun((z,0),ch)) in R:nxt.append((ch,z))
            cur=nxt;counts.append(len(cur))
            print('level',k,'surv',len(cur),cur[:12],flush=True)
        A,B=known[path];ch,z=(0,A*pow(B,-1,p**5)%p**5);assert cur==[(ch,z)]
        y=L.fun((z,0),ch);assert y in rhs
        # Unique RHS in the surviving depth-two disc, and a unit derivative.
        assert sum(tuple(h%p**2 for h in r)==tuple(h%p**2 for h in y) for r in rhs)==1
        h=p*p;diff=tuple(a-b for a,b in zip(L.fun((z+h,0),ch),y));assert all(r%h==0 for r in diff);D=tuple(r//h%p for r in diff);assert any(D)
        cert.append(dict(path=path,known=[A,B],patterns=P,rhs=sorted(rhs),counts=counts,derivative=D))
    json.dump(dict(covers=out,certificates=cert),open('twist_rational_complete.json','w'),indent=2)
    print('RATIONAL ABSCISSA COMPLETENESS PASS',flush=True)
