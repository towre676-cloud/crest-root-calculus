from itertools import product
from math import gcd
import sympy as s

def add(P,Q,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u:
        if (y+v)%p==0:return None
        m=3*x*x*pow(2*y,-1,p)%p
    else:m=(v-y)*pow(u-x,-1,p)%p
    a=(m*m-x-u)%p
    return a,(m*(x-a)-y)%p

def mul(n,P,p):
    R=None
    while n:
        if n&1:R=add(R,P,p)
        P=add(P,P,p);n//=2
    return R

def xx(P):return None if P is None else P[0]

def prime_pairs(p,i,r):
    T=[None,(1,0),(0,i),(0,-i%p),(-2%p,3*i%p),(-2%p,-3*i%p)]
    G=(-pow(2,-1,p)%p,3*i*r*pow(4,-1,p)%p)
    lookup={}
    P=None
    for k in range(44):
        for t,tors in enumerate(T):lookup[(k,t)]=xx(add(P,tors,p))
        P=add(P,G,p)
    sq={}
    for y in range(p):sq.setdefault(y*y%p,[]).append(y)
    allowed=set()
    for x in range(p):
        for y in sq.get((pow(x,6,p)-1)%p,[]):
            P=(x*x%p,y)
            Q=(pow(x,-2,p),i*y*pow(x,-3,p)%p) if x else None
            allowed.add((xx(mul(4,P,p)),xx(mul(4,Q,p))))
    for y in [i,-i%p]:allowed.add((None,xx(mul(4,(0,y),p))))
    return lookup,allowed

def run():
    A=[(k,t,l,v) for k in range(44) for l in range(44) if k!=l and abs(k*k-l*l)<=85 for t in range(6) for v in range(6)]
    print('initial',len(A))
    for p in s.primerange(17,1000):
        if p%8!=1:continue
        i=next(x for x in range(p) if x*x%p==p-1)
        r=next(x for x in range(p) if x*x%p==2)
        for a,b in product([i,-i%p],[r,-r%p]):
            lookup,allowed=prime_pairs(p,a,b)
            A=[(k,t,l,v) for k,t,l,v in A if (lookup[k,t],lookup[l,v]) in allowed]
        print(p,len(A))
        if not A:break
    print(A)
if __name__=='__main__':run()
