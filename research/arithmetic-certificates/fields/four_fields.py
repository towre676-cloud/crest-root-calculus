"""Exact four-specialization certificate. Requires SymPy."""
import sympy as S
from itertools import product
from math import prod,isqrt
x,Y,t,z,B=S.symbols('x Y t z B')
R=x*(x*x-9)/(x*x-1)
U=R**2+729/R**2
assert S.cancel(R-27/R-(z*(z*z-36)/(z*z-4)).subs(z,x-3/x))==0
r=S.Matrix([[1,3],[-1,1]])
s=S.diag(-1,1)
j=S.Matrix([[0,-3],[1,0]])
def act(m):
    return S.cancel((m[0,0]*x+m[0,1])/(m[1,0]*x+m[1,1]))
deck={act(r**i*s**k*j**h) for i,k,h in product(range(3),range(2),range(2))}
assert len(deck)==12
for y in [act(m) for m in (r,s,j)]:
    assert S.cancel(U.subs(x,y)-U)==0
H=Y*(Y-36)**2-2*t*t*(Y-4)**2
disc=S.factor(S.discriminant(H,Y)/(2*t*t))
print('Discriminant divided by 2t²',disc)
h=S.sqrt(-3)
assert S.expand((z-2*h)**3-(z**3-36*z-6*h*(z**2-4)))==0
d=3*S.sqrt(-6)
V=lambda y:S.radsimp((y-d)/(y+d))
assert S.simplify(V(56)-V(1)*V(27)*V(0)**3)==0
assert S.simplify(V(89)-V(1)/V(27)*V(9)**3)==0
T=(1,27,56,89)
for p,b,c in ((5,1,27),(29,27,1)):
    assert S.isprime(p) and (b*b+54)%p==0 and (b*b+54)%(p*p) and (c*c+54)%p
sq=[2]
for a in T:
    u=54+2*a*a
    q=S.Poly(S.cancel(U-u).as_numer_denom()[0],x)
    assert q.degree()==12 and q.gcd(q.diff()).degree()==0
    v=int(disc.subs(t,a));assert v>0 and isqrt(v)**2==v
    h0=H.subs(t,a)
    assert S.Poly(h0,Y).is_irreducible
    sq.append(prod(p for p,f in S.factorint(u+54).items() if f%2))
    print('t, u, squarefree A², cubic',a,u,sq[-1],S.expand(h0))
assert sq==[2,110,174,1595,638]
for i in range(1,32):
    n=prod(p for k,p in enumerate(sq) if i>>k&1)
    assert isqrt(n)**2!=n
print('Both cubic dependencies and independent quadratic classes verified.')
