"""Enumerate a rational orbit-height ball using primitive branch linear forms."""
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd,isqrt,prod
from pathlib import Path
import json,gzip
import numpy as np
from orbit_height import orbit_input,orbit_ranks,chart
from rational import normalized,sf,factors,square

def branches(f,s,ds):
    b,_,offset,scale=normalized(f);L=f[-1]
    ls=[];ks=[]
    for bi,di in zip(b,ds):
        e=offset+scale*bi
        root=s+F(L,e)
        ls.append((root.denominator,-root.numerator))
        ks.append(sf(-di*root.denominator*scale*e))
    return ls+[(1,-s)],ks+[1]

def det(u,v):return u[0]*v[1]-u[1]*v[0]

def square_vectors(ls,ks):
    i,j=min(combinations(range(6),2),key=lambda pair:len(factors(ks[pair[0]]*ks[pair[1]]*det(ls[pair[0]],ls[pair[1]]))))
    gamma=sf(ks[i]*ks[j])
    # A prime of the i-th squarefree coefficient is in gamma or divides the determinant.
    S=factors(gamma*abs(det(ls[i],ls[j])))
    for signs in (1,-1):
        for bits in product((0,1),repeat=len(S)):
            w=signs*prod(q for q,t in zip(S,bits) if t)
            ws=[sf(w*ks[i]*k) for k in ks]
            if all(det(ls[a],ls[b])%gcd(ws[a],ws[b])==0 for a,b in combinations(range(6),2)):
                yield ws

def exhaustive(f,tw,dslist):
    s=orbit_input(tuple(f));H=chart(s)[-1]
    assert orbit_ranks(tuple(tw*c for c in f),1)<=1
    found=set()
    if square(F(tw*f[0])):found.add(F(0))
    checks=0;vectors=0
    for ds in dslist:
        ls,ks=branches(f,s,ds)
        for ws in square_vectors(ls,ks):
            limits=[isqrt((abs(a)+abs(b))*H//abs(w)) for (a,b),w in zip(ls,ws)]
            i,j=sorted(range(6),key=limits.__getitem__)[:2]
            D=det(ls[i],ls[j]);m,n=ls[i];u,v=ls[j]
            jj=np.arange(1,limits[j]+1,dtype=np.int64);V=ws[j]*jj*jj
            vectors+=1;checks+=limits[i]*limits[j]
            if not len(jj):continue
            for ii in range(1,limits[i]+1):
                U=ws[i]*ii**2
                A=v*U-n*V;B=m*V-u*U
                valid=(A%D==0)&(B%D==0)&(abs(A)<=H*abs(D))&(abs(B)<=H*abs(D))&(B*np.sign(D)>0)
                a=A[valid]//D;b=B[valid]//D
                for k in range(6):
                    if k in (i,j):continue
                    h=ls[k][0]*a+ls[k][1]*b;w=ws[k]
                    keep=(h%w==0)&(h*np.sign(w)>0)
                    a=a[keep];b=b[keep];sq=h[keep]//w
                    # Tested integers are < 2^53, exact multiplication verifies every square.
                    assert all(z<2**53 for z in sq)
                    test=np.rint(np.sqrt(sq)).astype(np.int64)
                    keep=test*test==sq
                    a=a[keep];b=b[keep]
                    if not len(a):break
                for aa,bb in zip(a,b):
                    aa,bb=int(aa),int(bb)
                    if gcd(aa,bb)!=1:continue
                    X=F(bb,aa-s*bb)
                    if not square(tw*sum(c*X**k for k,c in enumerate(f))):raise ArithmeticError('Invalid fibre')
                    found.add(X)
    return found,dict(s=s,v_height=H,sign_vectors=vectors,pairs=checks)

def main():
    root=Path(__file__).resolve().parent
    rows={r['job']['seed']:r['job']['model']['f'] for r in json.load(gzip.open(root.parent/'parallel-perspectivity/full-menu/field-00.json.gz'))}
    for path in sorted((root/'rational-lists').glob('*.json')):
        job=json.loads(path.read_text());ds=job['unresolved'];f=rows[int(path.stem.split('_')[0])];tw=job['twist']
        if not ds or orbit_ranks(tuple(tw*c for c in f),1)>1:continue
        found,proof=exhaustive(f,tw,ds)
        job.update(finite_x=sorted(set(job['finite_x'])|set(map(str,found))),exhausted_height=proof)
        path.write_text(json.dumps(job,separators=(',',':')))
        print(path.name,proof,len(found),flush=True)
if __name__=='__main__':main()
