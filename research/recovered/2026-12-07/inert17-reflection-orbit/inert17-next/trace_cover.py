"""Trace constraints for four-form covers, independently of PARI."""
from real_cover import *
from rank_screen import bounds,sf
from basis_witnesses import card
from math import gcd
from itertools import combinations

@lru_cache(None)
def rational_rep(h):
    if h&6 or bool(h&32)!=bool(h&64):return None
    return (-1 if h&1 else 1)*(3 if h&8 else 1)*(5 if h&16 else 1)*(7 if h&32 else 1)

def model(ix,r):
    a,b=FORMS[ix[-1]];terms=[(u,a*t-b*u) for u,t in (FORMS[i] for i in ix[:-1])]
    L=a*r*prod(t for u,t in terms);roots=tuple(-L*u//t for u,t in terms);assert all(-L*u%t==0 for u,t in terms)
    return roots,L,a,b

@lru_cache(None)
def tor4(E):
    g=0
    for q in range(3,100,2):
        if prime_factors(q)!=[q] or len({x%q for x in E})<3:continue
        g=gcd(g,card(E,q))
        if g==4:return True
    return False

def matmul(A,B):
    a,b,c,d=A;h,k,l,m=B
    return (a*h+b*l,a*k+b*m,c*h+d*l,c*k+d*m)
def normalize(A):
    g=gcd(*A)
    if next(a for a in A if a)<0:g=-g
    return tuple(v//g for v in A)

@lru_cache(None)
def cover_data(ix,h):
    r=rational_rep(h)
    if r is None:return None
    roots,L,a,b=model(ix,r);M=(0,L,a,b);inv=(b,-L,-a,0)
    rank=[];ops=[]
    for d0 in (1,2):
        E=tuple(d0*t for t in roots);bd=bounds(E)['rank_upper'];rank.append(bd)
        if bd==0 and tor4(E):
            for t in roots:
                delta=prod(t-u for u in roots if u!=t)
                op=normalize(matmul(inv,matmul((t,delta-t*t,1,-t),M)))
                # x-coordinate formulas are in v-chart, conjugation may agree with trace torsion.
                pattern=tuple(sf(d0*(t-u)) if u!=t else sf(delta) for u in roots)
                ops.append((d0,op,pattern))
    return rank,ops

if __name__=='__main__':
    data=json.load(open('cover_3_2_1.json'));rows=[]
    for row in data['paths']:
        path=row['path'];opts=[]
        if row['witness']:
            rows.append(dict(path=path,status='rankzero'));continue
        for ix in combinations(range(6),4):
            h=reduce(xor,(path[i] for i in ix),0);r=cover_data(ix,h)
            if r is None:continue
            ranks,ops=r
            for d0 in (1,2):
                valid=[(op,patt) for e,op,patt in ops if d0==e]
                if not valid:continue
                target=tuple(sf(norm(EL[path[i]^path[ix[-1]]])) for i in ix[:-1]);good=sorted(set(op for op,patt in valid if target==patt));opts.append(dict(ix=ix,h=h,d0=d0,good=good,ranks=ranks))
        common=set.intersection(*[set(x['good']) for x in opts]) if opts else set()
        status='trace_empty' if any(not x['good'] for x in opts) else ('compare' if opts and not common else 'open')
        print(path,status,'common',sorted(common),'options',len(opts),flush=True)
        rows.append(dict(path=path,status=status,common=sorted(common),opts=opts))
    json.dump(rows,open('trace_3_2_1.json','w'),indent=2)
