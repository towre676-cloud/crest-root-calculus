"""Additional exact edge cases for the rational-map recognition and boundary census."""
import json
from sympy import Poly,QQ_I,I
from recognize import run
from gaussian_pullback import X,census
cases=[]
for name,f,expected in [
 ('identity',X**5-X+1,15),
 ('translation',(X+1)**5-X,15),
 ('reciprocal',X**6-X**5+X,15),
 ('ordinate rescaling',4*(X**5-X+1),15),
 ('gaussian change',((1+I)*X)**5-(1+I)*X+1,15),
 ('different branch divisor',X**5+1,None),
]:
 vals=[]
 for c in reversed(Poly(f,X,domain=QQ_I).all_coeffs()):
  a,b=c.as_real_imag();vals.append([str(a),str(b)])
 z=run(vals)
 assert z['map_exists']==(expected is not None)
 if expected:assert z['count']==expected
 cases.append(dict(case=name,count=z.get('count'),map_exists=z['map_exists']))
for name,u,v in [
 ('odd pole',1,X),
 ('even split pole',1,X**2),
 ('even nonsplit pole',2,X**2),
 ('nontrivial denominator',X**2+I,X-1),
 ('common factor cancellation',X**2,X),
]:
 r=census(Poly(u,X,domain=QQ_I),Poly(v,X,domain=QQ_I))
 poles=[x for x in r['points'] if 'base infinity' in x['kind']]
 if name=='odd pole': assert len(poles)==1 and poles[0]['kind'].startswith('ramified')
 if name=='even split pole':assert len(poles)==2
 if name=='even nonsplit pole':assert len(poles)==0
 cases.append(dict(case=name,count=r['count'],pole_count=len(poles)))
print(json.dumps(cases,indent=2))
