"""Exact rational Fricke-type inversion on the 3-parameter S3 genus-2 family."""
import sympy as s
q,m,n,z=s.symbols('q m n z',nonzero=True)
qp=s.cancel(3*(q+1)/(q-3))
assert s.cancel(3*(qp+1)/(qp-3)-q)==0
rr=[m*q,m*(q+3)/(q-1),m*(q-3)/(q+1)]
ss=[n*qp,n*(qp+3)/(qp-1),n*(qp-3)/(qp+1)]
c=3*m*n
for i in range(3):
 assert s.cancel(rr[i]*ss[2-i]-c)==0
F=s.prod(z*z-r*r for r in rr)
G=s.prod(z*z-R*R for R in ss)
P=s.prod(rr)
assert s.cancel(G.subs(z,c/z)+c**6/(P*P*z**6)*F)==0

def t(q):
 return s.cancel((q*(q*q-9)/(q*q-1))**2)
assert s.cancel(t(q)*t(qp)-729)==0
assert s.simplify(qp-q)!=0
print('PASS Fricke involution: q* = 3(q+1)/(q-3), c=3mn, exact sextic identity, t*t*=729')
for qa,ma,qb,mb in ((4,15,15,28),(5,3,9,10),(6,35,7,6)):
 assert s.cancel(qp.subs(q,qa)-qb)==0
 cc=c.subs({m:ma,n:mb})
 print('integer shapes',qa,'<->',qb,'inversion constant',cc,'twist A -> -A')