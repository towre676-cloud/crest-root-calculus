"""Exact finite checks for the reciprocal-height proof. Python 3 + SymPy.
No GRH, floating point, or rank oracle. General background: standard
2-isogeny descent, Mordell-Weil, Neron-Tate height, good reduction.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, isqrt
import sympy as s
from sieve import prime_pairs

x,z=s.symbols('x z'); I=s.I
U=x**4+8*x*z**3; V=4*z*(x**3-z**3)
assert s.expand((36*x**3-32*z**3)*U-64*x*z**2*V-36*x**7)==0
assert s.expand(4*x*x*z*U+(-x**3-9*z**3)*V-36*z**7)==0
N=-2*I*x**3*z-3*x*x*z*z+2*I*x*z**3; D=(x*x-z*z)*(x-I*z)**2
A=-6*x**3+4*I*x*x*z+5*x*z*z-4*I*z**3
B=3*x**3-6*I*x*x*z-8*x*z*z
AA=4*I*x**3+5*x*x*z-4*I*x*z*z-6*z**3
BB=-8*x*x*z+6*I*x*z*z+3*z**3
assert s.expand(A*N+B*D-3*x**7)==0
assert s.expand(AA*N+BB*D-3*z**7)==0
for e in (1,-1):
    n=N.subs(z,1) if e==1 else N.subs({x:-x,z:1})
    d=D.subs(z,1) if e==1 else D.subs({x:-x,z:1})
    assert s.expand(((x**6-1)*(e*I-x**3)**2-(x**4+1)*(1-x**4)**2)*d-x*x*(1-x**4)**2*n)==0
print('4 Bezout identities and 2 addition identities verified')

# Standard 2-isogeny descent on translated E_d and E'_d.
# All possible classes are squarefree signed divisors of b. Local tests
# require (m,e) primitive at the tested prime, including m=0 or e=0.
def obstruct(b1,a,b,p,k):
    q=p**k; sq={u*u%q for u in range(q)}
    return not any((b1*m**4+a*m*m*e*e+(b//b1)*e**4)%q in sq
                   for m in range(q) for e in range(q) if m%p or e%p)
for d,want in [(1,0),(-1,0),(2,0),(-2,1)]:
    sizes=[]
    for a,b in [(3*d,3*d*d),(-6*d,-3*d*d)]:
        candidates=[b1 for b1 in [1,-1,2,-2,3,-3,6,-6] if b%b1==0 and not (b>0 and a*a<4*b and b1<0)]
        remain=[b1 for b1 in candidates if not any(obstruct(b1,a,b,p,k) for p,k in [(2,5),(3,3)])]
        known={1,3} if b>0 else {1,-3}
        if d==-2 and b<0:
            assert 8**2==(-2)**3+a*(-2)**2+b*(-2)
            known|={-2,6}
        assert set(remain)==known
        sizes.append(len(remain))
    assert sizes[0]*sizes[1]==4*2**want
    print('rank twist',d,want,'descent sizes',sizes)

# Torsion via split good primes 17 and 41.
for p,n in [(17,18),(41,42)]:
    count=1+sum(1 for u in range(p) for v in range(p) if (v*v-u**3+1)%p==0)
    assert count==n
assert gcd(18,42)==6
# Six exhibited torsion points: O,(1,0),(0,+/-i),(-2,+/-3i).
# At (0,i), doubling has slope 0, so 2P=-P; translating by (1,0)
# gives (-2,-3i). Hence the exhibited six exhaust torsion.
assert s.expand(((I-0)/(0-1))**2-0-1)==-2

# Rational twist generator proof. x-coordinate after untwisting is rational.
def sq(q):
    return q>=0 and isqrt(q.numerator)**2==q.numerator and isqrt(q.denominator)**2==q.denominator
def dup(u):
    return None if u is None or u==1 else (u**4+8*u)/(4*(u**3-1))
small={F(a,b) for b in range(1,7) for a in range(-6,7) if gcd(a,b)==1 and sq(-2*(F(a,b)**3-1))}
assert small=={F(-1),F(-1,2),F(1)}
for u in [F(-1),F(-1,2)]:
    for _ in range(4):u=dup(u)
    assert u is not None
    M=max(abs(u.numerator),u.denominator)
    assert M.bit_length()==241
# 0.69 < log(2) < 0.70, c < 5/3, log(7)>28/15.
# Hence (240*.69-5/3)/512 < hhat(G0) < (241*.70+5/3)/512.
assert (240*F(69,100)-F(5,3))/512 > F(5,16)
assert (241*F(7,10)+F(5,3))/512 < F(2,5)
assert 16*F(5,3)/F(5,16)<86
print('primitive rational twist generator: 5/16 < canonical height < 2/5')

# All off-diagonal trace coefficient labels (sign absorbed into torsion).
A=[(k,t,l,v) for k in range(44) for l in range(44) if k!=l and abs(k*k-l*l)<=85 for t in range(6) for v in range(6)]
assert len(A)==7488
for p,want in [(17,102),(41,6),(73,4)]:
    i=next(j for j in range(p) if j*j%p==p-1)
    r=next(j for j in range(p) if j*j%p==2)
    for a,b in product([i,-i%p],[r,-r%p]):
        lookup,allowed=prime_pairs(p,a,b)
        A=[(k,t,l,v) for k,t,l,v in A if (lookup[k,t],lookup[l,v]) in allowed]
    assert len(A)==want
    print('split prime',p,'labels',len(A))
assert A==[(0,2,4,0),(0,3,4,0),(4,0,0,2),(4,0,0,3)]
# Diagonal fibers: N/D is the x-coordinate of P+Q, with x -> -x for P-Q.
# Target coordinates 0,1,-2,infinity exhaust torsion.  Quadratic
# subfields of K are Q(i), Q(sqrt2), Q(sqrt(-2)); exclude -7,-3,+3.
assert s.expand((N-D).subs(z,1)+(x**4+x*x+1))==0
w=s.symbols('w')
assert s.expand((N+2*D).subs({x:I*w,z:1})-(2*w**4-6*w**3+7*w*w-6*w+2))==0
assert s.expand((N.subs({x:I*w,z:1}))+w*(2*w*w-3*w+2))==0
assert s.discriminant(2*w*w-3*w+2,w)==-7
# w+1/w satisfies 2t^2-6t+3, discriminant 12.
assert s.discriminant(2*w*w-6*w+3,w)==12
points=[(0,I),(0,-I),(1,0),(-1,0)]
for u,v in [(I,I*s.sqrt(2)),(I*s.sqrt(2),3*I),(I/s.sqrt(2),3*I*s.sqrt(2)/4)]:
    points.extend([(a*u,b*v) for a,b in product([1,-1],repeat=2)])
assert len(set(points))==16
assert all(s.simplify(v*v-u**6+1)==0 for u,v in points)
print('16 distinct affine points + 2 infinities = 18')

# Original Richelot example: exact arithmetic in Q(zeta6).
t=s.symbols('t'); zz=s.Rational(1,2)+s.sqrt(3)*I/2
roots=[s.expand(zz**k) for k in range(6)]
def pairings(items):
    if not items:
        yield ();return
    a=items[0]
    for b in items[1:]:
        for rest in pairings([k for k in items if k not in (a,b)]):
            yield ((a,b),)+rest
pairs=list(pairings(list(range(6))))
def normpair(P):return tuple(sorted(tuple(sorted(q)) for q in P))
rows=[]
for P in pairs:
    coeff=[[s.expand(roots[a]*roots[b]),s.expand(-roots[a]-roots[b]),1] for a,b in P]
    det=s.simplify(s.Matrix(coeff).det())
    stable=normpair(P)==normpair([((-a)%6,(-b)%6) for a,b in P])
    rows.append((P,det==0,stable))
assert len(rows)==15 and sum(r[1] for r in rows)==4 and sum(r[2] for r in rows)==3
assert sum(r[1] and r[2] for r in rows)==2
print('Richelot: 15 kernels, 4 split, 3 rational, 2 rational split')

# Fan-von Kanel's published rational parametrization: exact negative controls.
X,Y,Z=s.symbols('X Y Z')
ts=[(Y-Z)*(X*Y+X*Z-Z*Z),X*Z*Z+Y*Z*Z-X*X*Y-Z**3,X*(Z*Z-Y*Y-X*Z),Z*(Y*Z-X*Z+X*X-Y*Y)]
def tau(a,b,c):
    v=[s.simplify(t.subs({X:a,Y:b,Z:c})) for t in ts]
    return [s.simplify(-s.prod(v[j] for j in range(4) if j!=i)*sum(v)) for i in range(4)]+[s.prod(v)]
for u in [I,-1]:
    v=tau(0,u,1)
    assert v[2]!=0 and all(v[j]==0 for j in [0,1,3,4])
print('natural sextic and quintic plane models hit cusp e2; not non-degenerate via this chart')
print('ALL CHECKS PASSED')
