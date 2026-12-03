"""Split-quintic covering collection over Q. All local filters are necessary."""
from fractions import Fraction
from functools import reduce, lru_cache
from itertools import product, combinations
from math import gcd,prod,isqrt
from cypari2 import Pari
import json
p=Pari()
x=p('x')
def factors(n):
    return [int(a) for a in p.factorint(abs(n))[0]]
def sf(n):
    return (-1 if n<0 else 1)*prod(int(q) for q,e in p.factorint(abs(n)).python() if e%2)
def normalized(f):
    roots=[Fraction(str(t)) for t in p.nfroots(None,p.Polrev(f))]
    if len(roots)!=5:raise ValueError('Five distinct rational roots required')
    e=sorted(int(v*f[-1]) for v in roots)
    scale=reduce(gcd,(v-e[0] for v in e))
    b=tuple((v-e[0])//scale for v in e)
    return b,sf(scale),e[0],scale
def localclass(v,q):
    if not v:raise ValueError('zero has no squareclass')
    parity=0
    while v%q==0:v//=q;parity^=1
    if q==2:
        return parity+2*int(v%8 in (3,7))+4*int(v%8 in (3,5))
    return parity+2*int(pow(v%q,(q-1)//2,q)!=1)
def signature(v):
    return tuple(sum(((w>>bit)&1)<<i for i,w in enumerate(v)) for bit in range(3))
@lru_cache(None)
def local(b,d,q):
    unit=8 if q==2 else q
    dc=localclass(d,q)
    ans=set()
    def disk(v,m):
        cs=[]
        for root in b:
            diff=v-root
            if not diff or m%((q**int(p.valuation(diff,q)))*unit):cs.append(None)
            else:cs.append(localclass(diff,q))
        missing=cs.count(None)
        if missing<=1:
            total=reduce(int.__xor__,(a for a in cs if a is not None),dc)
            if missing:cs[cs.index(None)]=total
            elif total:return
            ans.add(signature(cs));return
        for i in range(q):disk(v+i*m,m*q)
    disk(0,1)
    ans.add(signature([dc]*5))
    if q==2:
        for j in (1,2):
            for u in (1,3,5,7):
                cs=[localclass((u-(1<<j)*v)*(1<<j),q) for v in b]
                if reduce(int.__xor__,cs,dc)==0:ans.add(signature(cs))
    return frozenset(ans)
def signs(b,d):
    return [m for j in range(6) if ((m:=sum(1<<i for i in range(j,5))).bit_count()%2)==(d<0)]
def setup(b,d):
    S=sorted({2,*factors(d),*(q for a,c in combinations(b,2) for q in factors(a-c))})
    loc=[local(b,d,q) for q in S]
    return S,loc,[sorted({v[0] for v in l}) for l in loc]
if __name__=='__main__':
 import gzip
 rs=json.load(gzip.open('pxwork/research/parallel-perspectivity/full-menu/field-00.json.gz'))
 seen=set()
 for r in rs:
    b,d,offset,scale=normalized(r['job']['model']['f'])
    if b in seen:continue
    seen.add(b);S,loc,m=setup(b,d);print(r['job']['seed'],d,S,[len(v) for v in m],3*prod(map(len,m)),flush=True)

def surviving_classes(b,d):
    import numpy as np
    S,loc,opts=setup(b,d)
    choices=[signs(b,d),*opts]
    rows=np.array(np.meshgrid(*choices,indexing='ij'),dtype=np.uint8).reshape(len(choices),-1).T
    for q in [*S,*(int(v) for v in p.primes(97) if int(v) not in S)]:
        allowed=np.zeros(32768,dtype=bool)
        for mask,u,v in local(b,d,q):allowed[mask+(u<<5)+(v<<10)]=True
        digits=[localclass(n,q) for n in [-1,*S]]
        idx=np.zeros(len(rows),dtype=np.uint16)
        for bit in range(3):
            u=np.zeros(len(rows),dtype=np.uint16)
            for j,c in enumerate(digits):
                if (c>>bit)&1:u^=rows[:,j]
            idx|=u<<(5*bit)
        rows=rows[allowed[idx]]
    return [tuple(prod(n for j,n in enumerate([-1,*S]) if (int(row[j])>>i)&1) for i in range(5)) for row in rows]

@lru_cache(None)
def torsion_x(aa):
    E=p.ellinit(aa)
    if p.ellrootno(E)==-1:return None
    if p.ellrank(E)[1]!=0:return None
    _,orders,gens=p.elltors(E)
    xs=set()
    for mult in product(*(range(int(o)) for o in orders)):
        P=p([0])
        for j,n in enumerate(mult):P=p.elladd(E,P,p.ellmul(E,gens[j],n))
        if len(P)>1:xs.add(Fraction(str(P[0])))
    return xs

def cover(b,ds,ix):
    h=sf(prod(ds[i] for i in ix))
    R=[b[i] for i in ix]
    if len(R)==3:
        L=h
        roots=[h*v for v in R]
    else:
        anchor=R.pop()
        delta=[anchor-v for v in R]
        L=h*prod(delta)
        roots=[-L//v for v in delta]
    shift=min(roots)
    rr=[r-shift for r in roots]
    # Divide out every common square of the root differences.
    common=reduce(gcd,rr)
    factor=isqrt(common//sf(common))
    r,s,t=[n//factor**2 for n in rr]
    aa=(0,-(r+s+t),0,r*s+s*t+t*r,-r*s*t)
    xs=torsion_x(aa)
    if xs is None:return None
    original={z*factor**2+shift for z in xs}
    ts=({z/L for z in original} if len(ix)==3 else
        {anchor+L/z for z in original if z}|{Fraction(anchor)})
    return ts,dict(indices=ix,twist=h,elliptic=list(aa),shift=shift,scale=factor)

def square(n):
    return n>=0 and isqrt(n.numerator)**2==n.numerator and isqrt(n.denominator)**2==n.denominator

def solve(f,twist=1):
    b,d,offset,scale=normalized(f);d=sf(d*twist)
    classes=surviving_classes(b,d)
    accepted=set(map(Fraction,b));cert=[];unresolved=[]
    for ds in classes:
        for k in (3,4):
            for ix in combinations(range(5),k):
                res=cover(b,ds,ix)
                if res is None:continue
                candidates,desc=res
                accepted.update(t for t in candidates if square(d*prod(t-u for u in b)))
                cert.append(dict(classes=ds,**desc))
                break
            else:continue
            break
        else:unresolved.append(ds)
    return dict(twist=twist,classes=len(classes),witnesses=cert,unresolved=unresolved,
                finite_x=sorted(str((scale*t+offset)/f[-1]) for t in accepted))

