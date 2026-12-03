"""Local square classes on a split sextic over the Gaussian rationals."""
from itertools import product
from functools import lru_cache
from math import prod, isqrt
from operator import xor
from functools import reduce

def mul(x,y):
    a,b=x
    c,d=y
    return (a*c-b*d,a*d+b*c)
def sub(x,y):
    return x[0]-y[0],x[1]-y[1]
def norm(x):
    return x[0]**2+x[1]**2
def power(x,n):
    a=(1,0)
    for _ in range(n):
        a=mul(a,x)
    return a
def divrem(x,y):
    a,b=mul(x,(y[0],-y[1]))
    d=norm(y)
    z=((a+d//2)//d,(b+d//2)//d)
    return z,sub(x,mul(z,y))
def primes(n):
    for q in range(2,n+1):
        if all(q%d for d in range(2,isqrt(q)+1)):
            yield q
def above(q):
    if q==2:return [(1,1)]
    if q%4==3:return [(q,0)]
    for a in range(1,isqrt(q)+1):
        b=isqrt(q-a*a)
        if b*b+a*a==q:
            return [(a,b),(a,-b)]
def forms(s):
    return [(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,1-s)]
def eval_forms(s,A,B):
    return [(a*A[0]+b*B[0],a*A[1]+b*B[1]) for a,b in forms(s)]
zero=(0,0)
one=(1,0)
imag=(0,1)
def digits(pi):
    a,b=pi
    if b==0:return list(product(range(a),repeat=2))
    return [(x,0) for x in range(norm(pi))]
def residue(x,m):
    return divrem(x,m)[1]
@lru_cache(None)
def odd_squares(pi):
    return {residue(mul(d,d),pi) for d in digits(pi) if d!=zero}
@lru_cache(None)
def dyadic():
    pi=(1,1)
    mod=power(pi,5)
    units={residue((a,b),mod) for a in range(8) for b in range(8) if (a+b)%2}
    squares={residue(mul(u,u),mod) for u in units}
    assert len(units)==16 and len(squares)==2
    result={}
    for bits in product([0,1],repeat=3):
        u=one
        for j,v in enumerate([imag,(1,2),(1,4)]):
            if bits[j]:u=mul(u,v)
        for w in squares:
            result[residue(mul(u,w),mod)]=sum(e<<(i+1) for i,e in enumerate(bits))
    assert len(result)==16
    return result
def strip(x,pi):
    assert x!=zero
    v=0
    while True:
        y,r=divrem(x,pi)
        if r!=zero:return v,x
        x=y
        v+=1
def sc(x,pi):
    v,u=strip(x,pi)
    if pi==(1,1):return (v%2)^dyadic()[residue(u,power(pi,5))]
    return (v%2)+2*int(residue(u,pi) not in odd_squares(pi))
def disk_points(pi):
    for rev in [False,True]:
        yield rev,zero,int(rev)
def children(pi,rev,z,n):
    step=power(pi,n)
    for i in digits(pi):
        u,v=mul(i,step)
        yield rev,(z[0]+u,z[1]+v),n+1
def local(s,c,pi):
    extra=5 if pi==(1,1) else 1
    ans=set()
    stack=list(disk_points(pi))
    while stack:
        rev,z,n=stack.pop()
        A,B=(one,z) if rev else (z,one)
        vals=eval_forms(s,A,B)
        codes=[sc(v,pi) if v!=zero and strip(v,pi)[0]+extra<=n else None for v in vals]
        if codes.count(None)>1:
            assert n<24
            stack.extend(children(pi,rev,z,n))
            continue
        forced=reduce(xor,(a for a in codes if a is not None),sc((c,0),pi))
        if None in codes:codes[codes.index(None)]=forced
        elif forced:continue
        ans.add(tuple(v^codes[-1] for v in codes[:-1]))
    return ans
def support(s,c):
    h=2*c
    for a,b in forms(s):
        for u,v in forms(s):
            if a*v!=b*u:h*=abs(a*v-b*u)
    factors=[]
    q=2
    while q*q<=abs(h):
        if h%q==0:
            factors.extend(above(q))
            while h%q==0:h//=q
        q+=1
    if abs(h)>1:factors.extend(above(abs(h)))
    return factors
def classmap(basis,pi):
    v=[sc(a,pi) for a in basis]
    a=[0]
    for u in v:a.extend([x^u for x in a])
    return a
def solve(s,c,bound=43,verbose=False):
    S=support(s,c)
    basis=[imag]+S
    loc=[local(s,c,pi) for pi in S]
    masks=[sorted({tuple(v%2 for v in d) for d in D}) for D in loc]
    if verbose:print('support',S,'local sizes',list(map(len,loc)),'parities',list(map(len,masks)),flush=True)
    # The product of the five ratios is c up to squares. Recover the unit bits at 1+i.
    paths=[]
    dyadic_map=classmap(basis,S[0])
    dyadic_set=loc[0]
    for choice in product(*masks):
        a=tuple(sum(v[i]<<(j+1) for j,v in enumerate(choice)) for i in range(5))
        base=tuple(dyadic_map[k] for k in a)
        for ds in dyadic_set:
            if all((x^y) in (0,dyadic_map[1]) for x,y in zip(ds,base)):
                paths.append(tuple(k+int(x!=y) for k,x,y in zip(a,ds,base)))
    history=[]
    for pi in S+[pi for q in primes(bound) for pi in above(q) if pi not in S]:
        allowed=local(s,c,pi)
        mp=classmap(basis,pi)
        paths=[a for a in paths if tuple(mp[t] for t in a) in allowed]
        history.append((pi,len(paths)))
    if verbose:print('history',history,flush=True)
    return basis,sorted(set(paths)),history
def representative(k,basis):
    return reduce(mul,(v for j,v in enumerate(basis) if k>>j&1),one)
if __name__=='__main__':
    basis,paths,hist=solve(3,2,23,True)
    print(len(paths),paths[:12])
