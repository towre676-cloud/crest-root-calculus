#!/usr/bin/env python3
"""Compile reflection equations, certify local exclusions, detect square-system isomorphisms,
construct elliptic quotient maps and find bounded witnesses. No completeness from search alone."""
from campaign import *
from pathlib import Path

def forms(key,h):
    s,d,c=key;a,b,e=h
    return [(Q(-d,a),Q((2*s-1)**2,a)),(Q(s*s*d,b),Q(-(s-2)**2,b)),(Q(-(s-1)**2*d,e),Q((s+1)**2,e))]

def local_hom(key,h,p,k):
    # Multiply by h rather than divide; differs from square by h².
    s,d,c=key;M=p**k;sq={i*i%M for i in range(M)}
    fs=[(-d,(2*s-1)**2),(s*s*d,-(s-2)**2),(-(s-1)**2*d,(s+1)**2)]
    out=[]
    for ch,ts in [(0,range(M)),(1,range(0,M,p))]:
        for t in ts:
            m,n=(t,1) if ch==0 else (1,t)
            if all(z*(a*m*m+b*n*n)%M in sq for (a,b),z in zip(fs,h)):out.append((ch,t))
    return out

def real_possible(fs):
    # q=t² positive; roots partition positive line; strict nonzero expressions
    r=sorted({Q(0)}|{-b/a for a,b in fs if -b/a>0});samples=[(a+b)/2 for a,b in zip(r,r[1:])]+[r[-1]+1]
    return any(all(a*t+b>0 for a,b in fs) for t in samples)

def equivalence(source,target):
    # source variable u = k*t or k/t, k positive rational; after clearing
    # the square denominator t² all three source forms match the target
    # forms up to positive rational squares. Check all permutations exactly.
    from itertools import permutations
    for perm in permutations(range(3)):
        for inv in (False,True):
            a,b=source[0];u,v=target[perm[0]]
            k2=(b*v/(a*u) if inv else b*u/(a*v))
            k=sqrtq(k2)
            if not k:continue
            factors=[]
            for (a,b),i in zip(source,perm):
                u,v=target[i];A,B=(b,a*k2) if inv else (a*k2,b)
                scale=A/u
                if B!=scale*v or sqrtq(scale) is None:break
                factors.append(str(sqrtq(scale)))
            else:return dict(k=str(k),inversion=inv,permutation=perm,square_multipliers=factors)
    return None

def witness_search(fs,N=300):
    # Enumerate positive rational t in each sign interval, with a bounded height.
    # Use integral numerators and denominator; do not infer nonexistence from failure.
    fac=[(a.numerator*(b.denominator),b.numerator*a.denominator,a.denominator*b.denominator) for a,b in fs]
    root=sorted({Q(0)}|{-b/a for a,b in fs if -b/a>0});bounds=[]
    for lo,hi in zip(root,root[1:]+[None]):
        mid=(lo+hi)/2 if hi else lo+1
        if all(a*mid+b>0 for a,b in fs):bounds.append((lo,hi))
    out=[]
    for n in range(1,N+1):
        for lo,hi in bounds:
            l=isqrt((lo*n*n).numerator//(lo*n*n).denominator)+1
            u=isqrt((hi*n*n).numerator//(hi*n*n).denominator) if hi else N
            for m in range(l,min(u,N)+1):
                if gcd(m,n)!=1:continue
                vv=[D*(a*m*m+b*n*n) for a,b,D in fac]
                if all(x>0 and isqrt(x)**2==x for x in vv):out.append(Q(m,n))
    return sorted(set(out))

def model_builder(fs,t0):
    # Four squares t² and the three affine expressions. Every triple gives a cubic;
    # the fourth product is elliptic via t² inversion and clearing a square factor.
    f=[(Q(1),Q(0)),*fs];rows=[]
    from basis_witnesses import times,card,vp,mod
    for i in range(5):
        ix=list(combinations(range(4),3))[i] if i<4 else (1,2,3)
        g=[f[j] for j in ix] if i<4 else [(b,a) for a,b in fs]
        a=prod(a for a,b in g);rs=[-b/a for a,b in g]
        from math import lcm
        den=lcm(*(r.denominator for r in rs));k=sf(a.numerator*a.denominator*den)*den
        E=tuple(sorted(int(r*k) for r in rs));assert list(E)==sorted(r*k for r in rs) and len(set(E))==3
        scale=sqrtq(Q(k**3)/a);assert scale
        row=dict(i=i,roots=E,k=k,reciprocal=i==4,indices=ix,y_multiplier=str(scale),rank_upper=bounds(E)['rank_upper'])
        if t0:
            x=k*(t0*t0 if i<4 else 1/(t0*t0));y=sqrtq(prod(x-e for e in E));assert y
            row.update(point=[str(x),str(y)])
            if len({r%11 for r in E})==3:
                n=card(E,11);P=times((x,y),n,E)
                if P is not None:
                    tt=-P[0]/P[1];v=vp(tt,11);row['formal_valuation']=v
                    if v==1 and n%11:row['basis_digit']=mod(tt/11,11)
            row['rank_one_certified']=row['rank_upper']==1 and row.get('formal_valuation')==1 and 'basis_digit' in row
        rows.append(row)
    return rows

if __name__=='__main__':
    keys=[tuple(b['key']) for b in json.load(open('basis_results.json'))['norm_height_bases']];results=[];refs=[]
    for key in keys:
        data=json.load(open('cover_'+'_'.join(map(str,key))+'.json'));ss=sorted({tuple(h) for row in data['rows'] for h in row.get('systems',[])})
        for h in ss:
            fs=forms(key,h);r=dict(key=key,scales=h,forms=[[str(x) for x in f] for f in fs],local=[],equivalences=[])
            if not real_possible(fs):r['status']='real_empty';results.append(r);continue
            for p,k in [(2,8),(3,4),(5,3),(7,3),(11,2),(13,2),(17,2),(19,2),(23,2),(31,1),(37,1),(41,1),(43,1),(47,1),(83,1)]:
                local=local_hom(key,h,p,k);r['local'].append([p,k,len(local)])
                if not local:break
            if not local:r['status']='local_empty';print(key,h,'excluded',r['local'][-1],flush=True);results.append(r);continue
            for source in refs:
                e=equivalence(forms(source['key'],source['scales']),fs)
                if e:r['equivalences'].append(dict(source_key=source['key'],source_scales=source['scales'],**e))
            w=witness_search(fs);r['witnesses']=[str(t) for t in w];r['models']=model_builder(fs,w[0] if w else None);r['status']='locally_possible'
            print(key,h,'witnesses',r['witnesses'],'equivalences',r['equivalences'],'ranks',[m['rank_upper'] for m in r['models']],flush=True)
            refs.append(r);results.append(r)
    json.dump(results,open('systems.json','w'),indent=2)
