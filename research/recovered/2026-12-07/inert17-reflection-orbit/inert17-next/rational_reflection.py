"""Necessary simultaneous rational-square conditions on reflection trace locus."""
from rank_screen import prime_factors,val
from math import isqrt
import json

def screen(sc,q,maxdepth=6):
    # t=m/n in primitive rational q-adic projective charts
    stack=[(0,0,0),(1,0,1)];left=[];nodes=0
    while stack:
        ch,z,k=stack.pop();nodes+=1
        m,n=(z,1) if ch==0 else (1,z)
        F=(25*n*n-2*m*m,18*m*m-n*n,4*n*n-2*m*m)
        good=True;unknown=False
        for f,h in zip(F,sc):
            if not f:unknown=True;continue
            a,u=val(f,q);b,v=val(h,q);prec=3 if q==2 else 1
            # coefficient is only fixed mod q^k, enough for unit precision if k>=a+prec
            if k<a+prec:unknown=True;continue
            if (a-b)%2:good=False;break
            r=u*pow(v,-1,q**prec)%q**prec
            if (r!=1 if q==2 else pow(r,(q-1)//2,q)!=1):good=False;break
        if not good:continue
        if not unknown or k>=maxdepth:left.append((ch,z,k));continue
        stack.extend((ch,z+i*q**k,k+1) for i in range(q))
    return len(left),nodes
if __name__=='__main__':
    out={}
    for sc in [(1,7,7),(2,14,14)]:
        rows=[]
        for q in range(2,300):
            if prime_factors(q)!=[q]:continue
            n,nd=screen(sc,q);rows.append([q,n,nd]);
            if not n:print('excluded',sc,q,flush=True);break
        else:print('survives all primes <300',sc,flush=True)
        out[str(sc)]=rows
    json.dump(out,open('rational_reflection_results.json','w'),indent=2)
