"""Uniform S3 genus-two family: exact Q(q) isogeny and kernel-character certificate.

For q rational outside {0, ±1, ±3}, A,m nonzero rationals, the branch
roots are ±m*q, ±m*(q+3)/(q-1), ±m*(q-3)/(q+1).
Every defining identity below holds in the rational function field Q(q);
weighted homogeneity extends it to arbitrary nonzero A,m. SymPy required.
"""
import json
import sympy as s

q,z = s.symbols("q z")
denom=(q*q-1)**2
r=(q,(q+3)/(q-1),(q-3)/(q+1))
S=s.cancel(sum(x*x for x in r))
Q=s.cancel(sum((r[i]*r[j])**2
               for i in range(3) for j in range(i)))
P=s.cancel(s.prod(x*x for x in r))
assert s.factor(S-(q**6+45*q*q+18)/denom)==0
assert s.factor(Q-(2*q**6+45*q**4+81)/denom)==0
assert s.factor(P-q*q*(q*q-9)**2/denom)==0

# Exact order-three lifted automorphism and S3 reflection.
sextic=s.prod(z*z-x*x for x in r)
rho=(z+3)/(1-z)
lift=-8/(1-z)**3
assert s.cancel((1-z)**6*sextic.subs(z,rho)-64*sextic)==0
rho2=s.cancel(rho.subs(z,rho))
assert s.cancel(rho2.subs(z,rho)-z)==0
assert s.cancel(lift*lift.subs(z,rho)*lift.subs(z,rho2))==1
assert s.cancel(-rho.subs(z,-z)-rho2)==0
assert s.cancel(lift.subs(z,-z)-lift*lift.subs(z,rho))==0

def psi3(a2,a4,a6,x):
    return 3*x**4+4*a2*x**3+6*a4*x**2+12*a6*x+4*a2*a6-a4*a4

def velu(a2,a4,a6,x):
    h=x**3+a2*x*x+a4*x+a6
    v=2*(3*x*x+2*a2*x+a4)
    w=4*h+x*v
    return v,h,a4-5*v,a6-4*a2*v-7*w

# E+:[a2,a4,a6]=[-S,Q,-P], E-:[Q,S*P,P**2] at A=m=1.
# Forward rational 3-isogeny kernel x=-3.
assert s.factor(psi3(-S,Q,-P,-3))==0
v,h,a4v,a6v=velu(-S,Q,-P,-3)
d=(S+Q)/3
assert s.factor(3*d-S-Q)==0
assert s.factor(3*d*d-2*S*d+a4v-S*P)==0
assert s.factor(d**3-S*d*d+a4v*d+a6v-P**2)==0
# Reverse rational 3-isogeny kernel x=P/3.
assert s.factor(psi3(Q,S*P,P**2,P/3))==0
v2,h2,a4v2,a6v2=velu(Q,S*P,P**2,P/3)
d2=-(3*S+Q/3)
assert s.factor((3*d2+Q)/9+S)==0
assert s.factor((3*d2*d2+2*Q*d2+a4v2)/81-Q)==0
assert s.factor((d2**3+Q*d2*d2+a4v2*d2+a6v2)/729+P)==0

# Exact Galois characters of the two 3-isogeny kernels.
kp=4*(q*q+3)/(q*q-1)
km=4*q*q*(q*q-9)**2*(q*q+3)/(9*(q*q-1)**3)
assert s.factor(h+(q*q+3)*kp*kp)==0
assert s.factor(h2-3*(q*q+3)*km*km)==0

def jinvariant(a2,a4,a6):
    b2,b4,b6=4*a2,2*a4,4*a6
    c4=b2*b2-24*b4
    c6=-b2**3+36*b2*b4-216*b6
    return s.cancel(1728*c4**3/(c4**3-c6**2))

# The X0(3) parameter P is itself a rational square in Q(q).
t=q*q*(q*q-9)**2/(q*q-1)**2
assert s.factor(P-t)==0
assert s.factor(jinvariant(-S,Q,-P)-(t+27)*(t+3)**3/t)==0
assert s.factor(jinvariant(Q,S*P,P**2)-
                (t+27)*(t+243)**3/t**3)==0
print(json.dumps({
    "parameter":"q rational excluding 0,+/-1,+/-3; m,A rational nonzero",
    "S":str(s.factor(S)), "Q":str(s.factor(Q)), "P":str(s.factor(P)),
    "rational_S3_lift":True,
    "isogeny_kernel_plus":"-3*A*m^2",
    "isogeny_kernel_minus":"A*m^4*P(q)/3",
    "forward_shift":"A*m^2*(S(q)+Q(q))/3",
    "dual_shift":"-A*m^4*(3*S(q)+Q(q)/3)",
    "kernel_characters":["-A*(q^2+3)","3*A*(q^2+3)"],
    "X0_3_parameter":"P(q) = (q*(q^2-9)/(q^2-1))^2",
    "all_Qq_rational_function_identities":True
},indent=2))
