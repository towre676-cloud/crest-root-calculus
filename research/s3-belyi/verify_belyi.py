#!/usr/bin/env python3
"""Independent symbolic proof checks for the six-sheeted S3/Fricke cover."""
import sympy as sp

q,t,x,u=sp.symbols('q t x u')
R=lambda z:(z+3)/(1-z)
S=lambda z:-z
J=lambda z:-3/z
Fr=lambda z:3*(z+1)/(z-3)
canon=lambda expr:sp.cancel(expr)
z=q
assert canon(R(R(R(z)))-z)==0
assert canon(S(S(z))-z)==0
assert canon(S(R(S(z)))-R(R(z)))==0
assert canon(J(J(z))-z)==0
assert canon(J(R(z))-R(J(z)))==0
assert canon(J(S(z))-S(J(z)))==0
assert canon(Fr(Fr(z))-z)==0

w=z*(z*z-9)/(z*z-1)
tq=canon(w*w)
assert canon(tq.subs(q,R(z))-tq)==0
assert canon(tq.subs(q,S(z))-tq)==0
assert canon(tq.subs(q,J(z))*tq-729)==0
assert canon(tq.subs(q,Fr(z))*tq-729)==0
assert sp.factor(sp.diff(w,z)-(z*z+3)**2/(z*z-1)**2)==0
assert sp.factor(sp.diff(tq,z)-2*z*(z*z-9)*(z*z+3)**2/(z*z-1)**3)==0
assert sp.factor(tq+27-(z*z+3)**3/(z*z-1)**2)==0

sextic=x**6-(t+18)*x**4+(2*t+81)*x**2-t
assert sp.factor(sextic.subs(x,q).subs(t,tq))==0
cubic=x**3-(t+18)*x**2+(2*t+81)*x-t
assert sp.factor(sp.discriminant(cubic,x)-256*t*(t+27)**2)==0

jp=lambda s:(s+27)*(s+3)**3/s
jm=lambda s:(s+27)*(s+243)**3/s**3
assert canon(jp(729/t)-jm(t))==0
assert canon(jm(729/t)-jp(t))==0
S_j=lambda v:v**3+36*v**2-1916*v-50976
assert canon(jp(t)+jm(t)-S_j(t+729/t))==0
assert sp.factor(sp.diff(S_j(u),u).subs(u,54))==10720

# Recognition cubic is resultant of two equations in q up to 6a.
a,b,c=sp.symbols('a b c')
K=lambda a,b,c:a*a*b-a*a*c-a*b*b-6*a*b*c-a*c*c-b*b*c+b*c*c
F=b*q*q-(a+b)*q-3*a
G=c*q*q+(c-a)*q+3*a
assert sp.factor(sp.resultant(F,G,q)+6*a*K(a,b,c))==0
qhat=-3*a*(b+c)/(2*b*c+a*(c-b))
assert sp.factor(F.subs(q,qhat)+6*a*b*K(a,b,c)/(a*b-a*c-2*b*c)**2)==0
assert sp.factor(G.subs(q,qhat)+6*a*c*K(a,b,c)/(a*b-a*c-2*b*c)**2)==0

# Generic rational Fricke inversion: the three transformed roots are
# precisely the three reciprocals scaled by 3.
r1=q;r2=(q+3)/(q-1);r3=(q-3)/(q+1)
qstar=Fr(q)
rrstar=[qstar,(qstar+3)/(qstar-1),(qstar-3)/(qstar+1)]
for aa,bb in zip(rrstar,[3/r3,3/r2,3/r1]):
    assert canon(aa-bb)==0
W=sp.symbols('W')
P=lambda v:sp.prod((W*W-r*r) for r in v)
assert canon(P(rrstar).subs(W,3/W)+(3**6/(r1*r2*r3)**2)*P([r1,r2,r3])/W**6)==0

print('PASS exact S3 Belyi, modular/Fricke, resultant recognizer and rational curve inversion identities')