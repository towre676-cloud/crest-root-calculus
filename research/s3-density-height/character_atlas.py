"""Complete quadratic-character atlas for rational S3 prime twists.

The source descent is computed on squareclass signatures; it never needs
an actual prime representative. One signature stands for  phi(M)/2^{s+2}
prime residue classes modulo M=8*product(Sodd). Tests against full descent
are in test_character_atlas.py.

Source Kummer local images from towre676-cloud crest-root S3 packet.
"""
import sys, math, itertools, json, collections
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import scan_s3 as src
from local_kummer import primes_of, pivots, orthogonal, local_class


def quadratic_mask(d, ell):
    """Return GF2 character of (d/p) from p mod8 and (p/ell)'s."""
    sign = int(d < 0)
    d=abs(d)
    two=0
    while d%2==0:
        d//=2;two^=1
    oddmask=0
    for i,e in enumerate(ell):
        v=0
        while d%e==0:
            d//=e;v^=1
        if v:
            oddmask ^= 1<<i
            if e%4==3:sign^=1
    assert d==1,('unexpected prime in determinant support',d)
    return sign,two,oddmask


def parity(dmask, p8, sigmask):
    neg,two,odd=dmask
    return ((neg and p8 in (3,7)) ^ (two and p8 in (3,5)) ^
            ((sigmask & odd).bit_count() & 1))


def nonsquare_mod_prime(p):
    for a in range(2,p):
        if pow(a,(p-1)//2,p)==p-1:
            return a
    raise AssertionError(p)


def character_dim_data(q):
    m, rr=src.roots(q)
    sq=[r*r for r in rr]
    dprods=[sq[i]-sq[j] for i in range(3) for j in range(i)]
    odd=sorted(set(p for d in dprods for p in primes_of(d))-{2})
    n=3+len(odd)
    # All local Kummer annihilators, one per local squareclass of p, sign.
    # The source's full basis cardinality theorem certifies completeness.
    rec={}
    for sign in (1,-1):
        for p8 in (1,3,5,7):
            es=[sign*p8*r*r for r in rr]
            v,_=src.local_basis(es,2)
            assert len(pivots(v))==3
            rec[(sign,2,p8)]=orthogonal(v,6)
        for ell in odd:
            for chi in (0,1):
                P=1 if chi==0 else nonsquare_mod_prime(ell)
                es=[sign*P*r*r for r in rr]
                v,_=src.local_basis(es,ell)
                assert len(pivots(v))==2
                rec[(sign,ell,chi)]=orthogonal(v,4)
    masks={d:quadratic_mask(d,odd) for d in set(dprods+[1,-1,2]+odd+[-d for d in dprods])}
    # Only fixed generators -1, 2, ell_i, then formal variable prime P.
    gens=[-1,2]+odd+[None]
    return dict(q=q,m=m,rr=rr,sq=sq,odd=odd,n=n,
                rec=rec,masks=masks,gens=gens,
                modulus=8*math.prod(odd),dprods=dprods)


def compute_dim(model,sign,p8,sigmask):
    odd=model['odd']; n=model['n'];rr=model['rr'];sq=model['sq']
    k=3;rows=[]
    for phi in model['rec'][(sign,2,p8)]:
        row=0
        for i,g in enumerate(model['gens']):
            c=local_class(p8,2) if g is None else local_class(g,2)
            row|=((phi&c).bit_count()&1)<<i
            row|=((phi&(c<<k)).bit_count()&1)<<(n+i)
        rows.append(row)
    for idx,ell in enumerate(odd):
        k=2
        b=(sigmask>>idx)&1
        for phi in model['rec'][(sign,ell,b)]:
            row=0
            for i,g in enumerate(model['gens']):
                c=(b<<1) if g is None else local_class(g,ell)
                row|=((phi&c).bit_count()&1)<<i
                row|=((phi&(c<<k)).bit_count()&1)<<(n+i)
            rows.append(row)
    # New prime: torsion gives full dimension-two image in the 4-bit Kummer group.
    k=2
    v=[]
    e=model['sq']
    for i in range(3):
        coord=[]
        for j in range(2):
            if i==j:
                d1=e[i]-e[(i+1)%3]
                d2=e[i]-e[(i+2)%3]
                char=parity(model['masks'][d1],p8,sigmask)^parity(model['masks'][d2],p8,sigmask)
                coord.append(2*char)
            else:
                d=e[i]-e[j]
                char=parity(model['masks'][sign*d],p8,sigmask)
                coord.append(1+2*char)
        v.append(coord[0]+(coord[1]<<2))
    assert len(pivots(v))==2,(model['q'],sign,p8,sigmask,v)
    for phi in orthogonal(v,4):
        row=0
        for i,g in enumerate(model['gens']):
            c=1 if g is None else 2*parity(model['masks'][g],p8,sigmask)
            row|=((phi&c).bit_count()&1)<<i
            row|=((phi&(c<<k)).bit_count()&1)<<(n+i)
        rows.append(row)
    # Real image; one nonzero class since all three branch abscissae are real.
    es=[sign*r*r for r in rr]
    lo,mid,_=sorted(es)
    x=(lo+mid)/2
    r=int(x<es[0])|(int(x<es[1])<<1)
    assert r in (1,2,3)
    for phi in orthogonal([0,r],2):
        row=int(bool(phi&1))|(int(bool(phi&2))<<n)
        rows.append(row)
    return 2*n-len(pivots(rows))


def run(qlo=4,qhi=100,output=None):
    rows=[]
    for q in range(qlo,qhi+1):
        data=character_dim_data(q)
        s=len(data['odd'])
        for sign in (1,-1):
            counts=collections.Counter()
            low=[]
            for p8 in (1,3,5,7):
                for sig in range(1<<s):
                    dim=compute_dim(data,sign,p8,sig)
                    counts[dim]+=1
                    if dim==2:low.append([p8,sig])
            total=4*(1<<s)
            assert sum(counts.values())==total
            rows.append(dict(q=q,sign=sign,m=data['m'],roots=data['rr'],
                             bad_odd_primes=data['odd'],modulus=data['modulus'],
                             signature_count=total,dimensions=dict(sorted(counts.items())),
                             rankzero_signatures=low,rankzero_signature_count=len(low),
                             prime_density_numerator=len(low),prime_density_denominator=total))
        print('q',q,'bad',len(data['odd']),'rank0 sig',rows[-2]['rankzero_signature_count'],rows[-1]['rankzero_signature_count'],flush=True)
    result={'scope':f'q={qlo}..{qhi}; prime twists +p and -p away from branch discriminant',
            'n':len(rows),'rows':rows}
    if output:Path(output).write_text(json.dumps(result,indent=1)+'\n')
    return result

if __name__=='__main__':
    a=int(sys.argv[1]) if len(sys.argv)>1 else 4
    b=int(sys.argv[2]) if len(sys.argv)>2 else a
    run(a,b,str(Path(__file__).resolve().parent/f'character_atlas_{a}_{b}.json'))