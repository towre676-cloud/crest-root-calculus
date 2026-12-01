"""Verify a residue-field certificate for small-prime saturation of a rank-three subgroup."""
import json
from pathlib import Path
import sys
from cypari2 import Pari
here=Path(__file__).resolve().parent;root=here.parent
d4=json.loads((here/'mask4-point.json').read_text())
d2=json.loads((here/'mask2-point.json').read_text())
data=json.loads((here/'saturation-1000.json').read_text())
p=Pari();p.allocatemem(350_000_000,silent=True)
p('fy='+d4['field']+';F=nfinit(fy);oa=Mod(1,fy)*['+','.join(d4['elliptic_coefficients'])+'];')
p('Y=Mod(y,fy);i=-(Y^5-10*Y^3+4*Y+1)/(5*Y^4-10*Y^2);t=Y+i;b=(i-t)*(4*i^3+3*t*i^2+2*t^2*i+t^3);c=(i-t)*(6*i^2+3*t*i+t^2);d=(i-t)*(4*i+t);G=[-c+b^2/4,-d+b*c/2-b^3/8];')
p('P2=Mod(1,fy)*['+','.join(d2['old_weierstrass'])+'];P4=Mod(1,fy)*['+d4['x']+','+d4['y']+'];ell=ellinit([0,oa[1],0,oa[2],oa[3]],F);')
assert p('vecmin(apply(z->ellisoncurve(ell,z),[G,P2,P4]))')
p('aa=apply(lift,oa);pp=apply(z->apply(lift,z),[G,P2,P4]);')
for key,rows in data.items():
 l=int(key);rr=[]
 for r in rows:
  assert p.isprime(r['p'])
  p(f'yp=Mod({r["y"]},{r["p"]});')
  assert p('subst(fy,y,yp)==0 && subst(deriv(fy),y,yp)!=0')
  p(f'ap=apply(z->subst(z,y,yp),aa);ep=ellinit([0,ap[1],0,ap[2],ap[3]],{r["p"]});pts=apply(v->apply(z->subst(z,y,yp),v),pp);')
  assert p('ep.disc!=0') and int(p('ellcard(ep)'))==r['order'] and r['order']%l==0
  p(f'nt=apply(z->ellmul(ep,z,{r["order"]//l}),pts);')
  pt=next(v for v in p('nt') if len(v)>1)
  assert p.ellmul(p('ep'),pt,l)==p('[0]')
  for q,point in zip(r['row'],p('nt')):
   assert p.ellmul(p('ep'),pt,q)==point
  rr.append(r['row'])
 assert len(rows)==3 and int(p('matdet(['+';'.join(','.join(map(str,r)) for r in rr)+'])'))%l!=0
assert sorted(map(int,data))==list(map(int,p('primes([2,1000])')))
print(json.dumps({'independent_points':3,'largest_certified_saturation_prime':997,'number_of_certified_primes':len(data),
                  'max_rational_residue_prime':max(r['p'] for rs in data.values() for r in rs),
                  'arbitrary_larger_index_primes':'unresolved'}))
