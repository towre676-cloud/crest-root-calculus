"""Select an actual prime in every signature, then independently recompute
its full local 2-Selmer group with source's uncompressed rank engine.
"""
import sys,math,collections,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import character_atlas as ca
sys.path.insert(0,str(Path(__file__).resolve().parent))
import fast_periodic_rank as fast
import scan_s3 as source

def primes_upto(n):
    bits=bytearray(b'\1')*(n+1)
    bits[0:2]=b'\0\0'
    for p in range(2,math.isqrt(n)+1):
        if bits[p]:bits[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(3,n+1,2) if bits[i]]

def run(qs=(4,5,9,13,23),limit=60000):
    available=primes_upto(limit)
    for q in qs:
        model=ca.character_dim_data(q)
        expected=4*(1<<len(model['odd']))
        reps={}
        for p in available:
            if any(p%ell==0 for ell in model['odd']):continue
            sig=(p%8,sum(((pow(p%ell,(ell-1)//2,ell)==ell-1)<<i) for i,ell in enumerate(model['odd'])))
            reps.setdefault(sig,p)
            if len(reps)==expected:break
        assert len(reps)==expected,(q,len(reps),expected)
        count=0;first_error=None
        fast.QS[q]=(model['rr'], math.prod(model['dprods']),[2]+model['odd'])
        start=time.time()
        for (p8,sg),p in reps.items():
            for sign in (1,-1):
                d1=ca.compute_dim(model,sign,p8,sg)
                d2=fast.rank(q,p,sign)
                assert d1==d2,(q,p,sign,p8,sg,d1,d2)
                count+=1
        print('q',q,'signature_classes',expected,'actual-prime independent tests',count,
              'largest_prime_representative',max(reps.values()),'elapsed',round(time.time()-start,2),flush=True)

if __name__=='__main__':
    run(tuple(map(int,sys.argv[1:])) if len(sys.argv)>1 else (4,5,9,13,23))