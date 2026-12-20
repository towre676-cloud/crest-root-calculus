"""Independent exact checker.  Python 3.10+, standard library only."""
import json, math
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from collections import Counter
here = Path(__file__).resolve().parent
def require(condition,*context):
    if not condition: raise ValueError(context)

def square(q):
    q=F(q)
    return q>=0 and math.isqrt(q.numerator)**2==q.numerator and math.isqrt(q.denominator)**2==q.denominator

def cubic(E,x):
    return math.prod(x-v for v in E)
def dx(E,x):
    return sum(math.prod(x-v for v in E if v!=u) for u in E)
def point(E,x,y):
    require(y!=0 and y*y==cubic(E,x),'point',E,x,y)
def velu(E,r,x):
    return x+2*dx(E,r)/(x-r)+4*cubic(E,r)/(x-r)**2
def form(q,s,t):
    return sum(a*s**(len(q)-1-j)*t**j for j,a in enumerate(q))

def verify_trace(w,E,X,Y):
    a,b=w['parameters']
    extra=w['extra_cover']
    if extra:
        s,t=extra['parameters']
        require(square(form(extra['quartic'],s,t)),'extra cover')
        c,d=[form(q,s,t) for q in extra['forms']]
        require((c or d) and c*b==a*d,'cover map')
    require(square(form(w['quartic'],a,b)),'quartic')
    u,v,h=[form(q,a,b) for q in w['forms']]
    i,j=w['ij']
    D=w['class_representative']
    H=w['search_roots']
    x,y=F(w['search_x']),F(w['search_y'])
    point(H,x,y)
    require(x==H[i]+D[i]*F(u,h)**2==H[j]+D[j]*F(v,h)**2,'conic')
    # Five projective inputs determine each homogeneous quartic here.
    k=3-i-j
    require(sorted([i,j,k])==[0,1,2] and len(D)==3)
    require(len(w['quartic'])==5 and all(len(g)==3 for g in w['forms']))
    tscale=None
    for z in range(5):
        A,B,C=[form(g,z,1) for g in w['forms']]
        require(D[i]*A*A+H[i]*C*C==D[j]*B*B+H[j]*C*C,'conic identity')
        lhs=D[k]*(D[i]*A*A+(H[i]-H[k])*C*C)
        rhs=form(w['quartic'],z,1)
        if rhs and tscale is None:
            tscale=F(lhs,rhs)
            require(tscale and square(tscale))
        require(lhs==(tscale or 0)*rhs,'quartic identity')
    require(tscale is not None)
    require(all(square(d*(x-e)) and square(d*(X-e0)) for d,e,e0 in zip(D,H,E)),'Kummer trace')
    if w['dual_kernel_x'] is None:
        require(x==X and y==Y and H==E,'direct map')
        return
    r=F(w['dual_kernel_x'])
    s=cubic(H,r)
    require(s and dx(H,r)**2==4*s*(3*r-sum(H)),'3-division')
    v0=velu(H,r,0)
    require(all(velu(H,r,x0)-v0==9*e for x0,e in zip(H,E)),'root transport')
    require(velu(H,r,x)-v0==9*X,'pullback x')
    slope=1-2*dx(H,r)/(x-r)**2-8*s/(x-r)**3
    require(abs(y*slope)==27*Y,'pullback y')

def prime(p):
    return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
def factors(n):
    n=abs(n)
    require(n>0)
    p=2
    while p*p<=n:
        k=0
        while n%p==0:
            k+=1
            n//=p
        if k: yield p,k
        p+=1
    if n>1: yield n,1
def val2(t): return (t&-t).bit_length()-1

def bound(E,x):
    a,z,b=E
    require(a<z==0<b)
    g=math.prod(p**(k//2) for p,k in factors(math.gcd(a,b)))
    a//=g*g
    b//=g*g
    x/=g*g
    require(all(k==1 for p,k in factors(math.gcd(a,b))))
    for h in a,b,b-a:
        for p,k in factors(h):
            if p!=2 and (a%p!=0 or b%p!=0):
                require(6%k==0,'bad odd valuation')
    u,v,w=sorted(map(val2,[a,b,b-a]))
    require(u==v<w)
    twocost=2*(u+w)+2
    lower=3*(b.bit_length()-1)-twocost
    if lower<=0:
        require((a,b)==(-1728,22) and a*b*(a-b)%17 and count((a,0,b),17)==12)
        lower+=6*4
    require(lower>0)
    c=max((1+abs(a*b))**2,4*(1+abs(a))*(1+b))
    upper=3*max(abs(x.numerator),x.denominator).bit_length()+c.bit_length()
    return math.isqrt((144*upper)//lower)

@lru_cache(maxsize=32)
def ffsquares(p):
    t=[0]*p
    for i in range(p): t[i*i%p]+=1
    return t
def count(E,p):
    a,_,b=E
    require(p>2 and prime(p) and a*b*(a-b)%p,'reduction')
    sq=ffsquares(p)
    return 1+sum(sq[i*(i-a)*(i-b)%p] for i in range(p))

def plus(U,V,E,p):
    if U is None: return V
    if V is None: return U
    x,y=U
    z,w=V
    if x==z and (y+w)%p==0:return None
    if x==z: s=dx(E,x)*pow(2*y,-1,p)%p
    else: s=(w-y)*pow(z-x,-1,p)%p
    k=(s*s+sum(E)-x-z)%p
    return (k,(s*(x-k)-y)%p)

def reduced_multiple(E,x,y,n,p):
    if x.denominator%p==0:return None
    V=tuple(q.numerator*pow(q.denominator,-1,p)%p for q in [x,y])
    U=None
    while n:
        if n&1:U=plus(U,V,E,p)
        V=plus(V,V,E,p)
        n>>=1
    return U

def check_row(w):
    E=w['roots']
    x,y=F(w['x']),F(w['y'])
    point(E,x,y)
    if 'quartic' in w:verify_trace(w,E,x,y)
    c=bound(E,x)
    require(c==w['index_bound'])
    red={p:count(E,p) for p in set(w['torsion_primes']+list(w['odd_saturation'].values()))}
    T=math.gcd(*(red[p] for p in w['torsion_primes']))
    if (w['q'],w['twist']) in [(8,-67),(12,-1)]:
        r=1454436 if w['q']==8 else 576
        s=cubic(E,r)
        require(T==12 and s and square(s) and dx(E,r)**2==4*s*(3*r-sum(E)),'torsion 12')
    else:
        require(T==4,'torsion')
    # The Kummer image of each rational 2-torsion point uses the
    # derivative of the cubic at its own root.
    for t in [None]+E:
        vals=[1 if t is None else t-e if e!=t else dx(E,e) for e in E]
        require(any(not square(v*(x-e)) for v,e in zip(vals,E)),'Kummer')
    for l in range(3,c+1,2):
        if not prime(l):continue
        p=w['odd_saturation'][str(l)]
        n=red[p]
        require(n%(l*T)==0 and reduced_multiple(E,x,y,n//l,p) is not None,'saturation',l,p)
    return c

# Finite split 2-descent.  Local images are found from actual
# local points until their known dimensions are attained.
BASE={8:(8576,252791),11:(341,27125),12:(351,1375),13:(559,74304),
      17:(1241,373760),18:(258875,635579),21:(10989,23680),27:(54656,99125)}
def canonical(E):
    t=E[1]
    g=math.prod(p**(k//2) for p,k in factors(math.gcd(E[0]-t,E[2]-t)))
    return [(v-t)//(g*g) for v in E]

def insert(pivots,s):
    while s:
        j=s.bit_length()-1
        if j not in pivots:
            pivots[j]=s
            return
        s^=pivots[j]
def reduce_vec(pivots,s):
    for j in sorted(pivots,reverse=True):
        if s>>j&1:s^=pivots[j]
    return s
def cls(t,p):
    require(t!=0)
    if p==0:return int(t<0)
    v=0
    while t%p==0:
        t//=p
        v^=1
    if p==2:return v+2*((t%8-1)//2)
    return v+2*int(pow(t,(p-1)//2,p)!=1)
def local(E,p):
    m={0:1,2:3}.get(p,2)
    B={}
    for t in E:
        a,b=[cls(t-e if t!=e else dx(E,t),p) for e in E[:2]]
        insert(B,a+(b<<m))
    if len(B)<m and p:
        for k in range(-2,16):
            for e in E:
                for j in [1,-1,3,5,7,2,4,6,8,9,11,13,17,19,23,29]:
                    # x = e + j*p^k. For a negative k use only -2,
                    # so clearing denominators leaves squareclasses unchanged.
                    if k==-1:continue
                    V=[(e-t)*p**(-k)+j if k<0 else e-t+j*p**k for t in E]
                    if 0 in V:continue
                    a,b,c=[cls(t,p) for t in V]
                    if a^b^c==0:insert(B,a+(b<<m))
                    if len(B)==m:return B
    require(len(B)==m,'local dimension',E,p,len(B))
    return B

def selmer_dimension(row):
    q,d=row['q'],row['twist']
    E=row.get('roots') or [row['e1'],row['e2'],row['e3']]
    require(d and abs(d)<=79 and all(k==1 for p,k in factors(d)))
    require(canonical(E)==canonical(sorted(d*z for z in (0,*BASE[q]))),'model',q,d)
    a,zero,b=E
    require(a<zero==0<b)
    S=sorted({2}|{p for v in (a,b,b-a) for p,_ in factors(v)})
    U=[-1]+S
    columns=[0]*(2*len(U))
    for p in [0]+S:
        basis=local(E,p)
        m={0:1,2:3}.get(p,2)
        for h in range(2):
            for i,v in enumerate(U):
                j=i+len(U)*h
                columns[j]=(columns[j]<<(2*m))+reduce_vec(basis,cls(v,p)<<(m*h))
    B={}
    for col in columns:insert(B,col)
    return len(columns)-len(B)

def hilbert(a,b,p):
    require(a*b)
    if p==0:return int(a<0 and b<0)
    def split(t):
        v=0
        while t%p==0:
            t//=p
            v+=1
        return v,t
    i,u=split(a)
    j,v=split(b)
    if p==2:
        return ((u-1)//2*((v-1)//2)+i*((v*v-1)//8)+j*((u*u-1)//8))%2
    return (i*j*((p-1)//2)+i*int(pow(v,(p-1)//2,p)!=1)+j*int(pow(u,(p-1)//2,p)!=1))%2

def valuation(n,p):
    require(n)
    v=0
    while n%p==0:
        v+=1
        n//=p
    return v

def check_pairing(E,rec):
    c,d=rec['c'],rec['d']
    S={0,2}|{p for v in (E[0],E[2],E[0]-E[2]) for p,_ in factors(v)}
    for h in c,d:
        require(len(h)==3 and square(math.prod(h)) and all(h))
        require(all(p in S for t in h for p,k in factors(t)))
        for p in S:
            m={0:1,2:3}.get(p,2)
            require(reduce_vec(local(E,p),cls(h[0],p)+(cls(h[1],p)<<m))==0,'not Selmer')
    lines=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        u,v,w=rec['Q'][i]
        require(c[j]*u*u-c[k]*v*v+(E[j]-E[k])*w*w==0 and math.gcd(u,v,w)==1,'conic')
        T=[(E[j]-E[k])*w,0,0,0]
        T[j+1]=c[j]*u
        T[k+1]=-c[k]*v
        g=math.gcd(*T)
        lines.append([z//g for z in T])
    require(sorted(S)==sorted(r['p'] for r in rec['places']))
    total=0
    for r in rec['places']:
        p,t,x,Y=r['p'],r['t'],r['X'],r['Y']
        require(t>0 and len(Y)==3)
        A=[x-e*t*t for e in E]
        if p==0:
            B=r['scale']
            require(B>0 and len(r['eps'])==3)
            centers=[2*t*B]
            for a,b,y,s in zip(A,c,Y,r['eps']):
                require(a*b>0 and s in (1,-1) and y>=0)
                require(y*y*abs(b)<=abs(a)*B**2<(1+y)**2*abs(b))
                centers.append(s*(2*y+1))
            values=[]
            for T in lines:
                mid=sum(u*v for u,v in zip(T,centers))
                require(abs(mid)>sum(map(abs,T[1:])))
                values.append(mid)
        else:
            N=r['N']
            for a,b,y in zip(A,c,Y):
                k=valuation(y,p)
                require(N>k+(p==2))
                require((a-b*y*y)%p**(N+k+valuation(b,p)+(p==2))==0)
            values=[sum(u*v for u,v in zip(T,[t]+Y)) for T in lines]
            require(all(valuation(s,p)+(3 if p==2 else 1)<=N for s in values))
        total+=sum(hilbert(u,v,p) for u,v in zip(values,d))
    require(total%2==1,'zero pairing')

if __name__=='__main__':
    data=json.loads((here/'points.json').read_text())
    more=json.loads((here/'additional.json').read_text())
    missing=json.loads((here/'remaining.json').read_text())
    pairs=json.loads((here/'pairings.json').read_text())
    key=lambda d:(d['q'],d['twist'])
    require(len(data)+len(missing)==350 and len(more)==38 and len(set(map(key,data+more+missing)))==388)
    require(Counter(row['q'] for row in data+missing)==Counter({8:54,11:42,12:47,13:35,17:38,18:43,21:53,27:38}))
    require(sum('quartic' not in w for w in data)==319)
    T={key(r):r for r in pairs}
    require(len(T)==len(pairs)==28)
    require(set(T)<=set(map(key,more)))
    for w in data+more+missing:
        dim=selmer_dimension(w)
        if key(w) in T:
            require(dim==5)
            check_pairing(w['roots'],T[key(w)])
        else:
            require(dim==3)
    print('Rank at most one verified on all 388 models, including',len(T),'nonzero Cassels pairings.')
    c=max(map(check_row,data+more))
    print('Verified',len(data)+len(more),'non-torsion witnesses and full prime saturation, including',len(data)-319,'new points.')
    print('Odd prime exclusions',sum(sum(prime(p) for p in range(3,w['index_bound']+1,2)) for w in data+more))
    print('Largest a priori free index bound',c)
    print('Open witness rows',sorted(map(key,missing)))
