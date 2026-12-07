from itertools import combinations
from fractions import Fraction as Q
from math import gcd,lcm,isqrt,prod
from rank_screen import bounds,sf,torsion
from basis_witnesses import card, torsion_certificate, times, vp, mod
from exact_orbit import sqrtq
import json
F=[(Q(1),Q(0)),(Q(-2,7),Q(25,7)),(Q(18),Q(-1)),(Q(1,7),Q(-2,7))]
models=[];q=Q(25,9)
for i in range(5):
 f=[F[j] for j in list(combinations(range(4),3))[i]] if i<4 else [(b,a) for a,b in F[1:]]
 a=prod(a for a,b in f);rs=[-b/a for a,b in f];den=lcm(*(r.denominator for r in rs));k=sf(a.numerator*a.denominator*den)*den # k/a square when multiplying den by squarefree a*den
 E=tuple(sorted(int(r*k) for r in rs));assert sorted(r*k for r in rs)==list(E)
 assert sqrtq(k**3/a) is not None
 X=k*(q if i<4 else 1/q);Y=sqrtq(prod(X-e for e in E));assert Y
 bd=bounds(E)['rank_upper']; tor=[(p,card(E,p)) for p in (11,13,17,19,23)]; cl=tuple(sf((X-e).numerator*(X-e).denominator) for e in E);non=cl not in torsion(E)
 print(i,E,k,X,Y,bd,non,tor, 'card11',card(E,11),flush=True)
 N=card(E,11)
 R=times((X,Y),N,E); j=vp(-R[0]/R[1],11);print('formal valuation',j,flush=True)
 models.append(dict(E=E,k=k,X=str(X),Y=str(Y),recip=i==4,rank_upper=bd,nontorsion=non,tor=tor,formal_v=j))
json.dump(models,open('twist_models.json','w'),indent=2)
