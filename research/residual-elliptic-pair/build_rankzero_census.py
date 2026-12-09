#!/usr/bin/env python3
"""Construct proof-replay certificates for 60 rank-zero S3 genus-two twists.

Source script uses only standard Python and the exact local Kummer group order.
No numerical rank oracle, L-functions or height-gap assumption.
"""
from itertools import product
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path
import json
from certify_residual_completion import primes_of, image_2_kummer, local_class, basis, annihilator, signed_squarefree_mask

SHAPES={13:(273,28,15),23:(1518,78,55)}


def squarefree(n):
 return all(n% (p*p) for p in range(2,isqrt(n)+1))


def local_basis_and_witness(es,p):
 vecs=[0]+[image_2_kummer(e,es,p) for e in es]
 witnesses=[{'kind':'infinity','vector':0}]+[{'kind':'2torsion','x':e,'vector':v}
                                               for e,v in zip(es,vecs[1:])]
 target=3 if p==2 else 2
 if len(basis(vecs))==target:return vecs,witnesses
 candidates=[Fraction(x) for x in range(-80,81)]
 for e in es:
  for s in range(-15,16):
   if not s:continue
   candidates.append(Fraction(e+s))
   for k in range(1,7):
    candidates.append(Fraction(e+s*p**k))
    candidates.append(Fraction(e)+Fraction(s,p**k))
 for k in range(1,6):
  for s in range(-12,13):
   if s and s%p:candidates.append(Fraction(s,p**k))
 for x in candidates:
  if x in es:continue
  try:v=image_2_kummer(x,es,p)
  except ValueError:continue
  if len(basis(vecs+[v]))>len(basis(vecs)):
   vecs.append(v)
   witnesses.append({'kind':'nonbranch_Qp_point','x':str(x),'vector':v})
   if len(basis(vecs))==target:break
 assert len(basis(vecs))==target,(es,p,len(basis(vecs)))
 return vecs,witnesses


def elliptic_order(es,p):
 if any((es[i]-es[j])%p==0 for i in range(3) for j in range(i)):return None
 def symbol(v):
  v%=p
  if not v:return 0
  return 1 if pow(v,(p-1)//2,p)==1 else -1
 return p+1+sum(symbol((x-es[0])*(x-es[1])*(x-es[2])) for x in range(p))


def primes_under(limit):
 for p in range(3,limit+1,2):
  if all(p%q for q in range(3,isqrt(p)+1,2)):yield p


def examine(q,A):
 roots=SHAPES[q]
 es=[A*r*r for r in roots]
 S=sorted({2}|{p for i in range(3) for j in range(i)
               for p in primes_of(es[i]-es[j])})
 gen=[-1]+S; n=len(gen);eqs=[]; local=[]
 for p in S:
  vecs,witnesses=local_basis_and_witness(es,p)
  k=3 if p==2 else 2
  local_eqs=[]
  for phi in annihilator(vecs,2*k).values():
   row=0
   for j,g in enumerate(gen):
    c=local_class(g,p)
    row |= ((phi&c).bit_count()&1)<<j
    row |= ((phi&(c<<k)).bit_count()&1)<<(n+j)
   eqs.append(row);local_eqs.append(row)
  local.append({'p':p,'witnesses':witnesses,'equations':local_eqs})
 a,b,c=sorted(es)
 x=Fraction(a+b,2)
 rv=int(x<es[0])+2*int(x<es[1])
 real_eq=[]
 for phi in annihilator([0,rv],2).values():
  row=int(bool(phi&1)) | (int(bool(phi&2))<<n)
  eqs.append(row);real_eq.append(row)
 dim=2*n-len(basis(eqs))
 # All four global rational 2-torsion Kummer classes are in the solution space.
 torsion=[]
 for i,e in enumerate(es):
  terms=[e-v for v in es]
  terms[i]=(e-es[(i+1)%3])*(e-es[(i+2)%3])
  mask=signed_squarefree_mask(terms[0],gen)|(signed_squarefree_mask(terms[1],gen)<<n)
  assert all(not ((row&mask).bit_count()&1) for row in eqs)
  torsion.append(mask)
 assert len(basis([0]+torsion))==2

 total=0; witness=[]
 if dim==2:
  for p in primes_under(200):
   order=elliptic_order(es,p)
   if order is None:continue
   total=gcd(total,order)
   witness.append([p,order])
   if total==4:break
  assert total in (4,12)
  if total==12:
   assert q==13 and A==-43
   # Rational order-three point from the exact Vélu kernel. No odd torsion
   # outside this subgroup by good-prime torsion gcd 12.
   r=-3*A*(21**2)
   a2=-sum(es);a4=sum(es[i]*es[j] for i in range(3) for j in range(i));a6=-es[0]*es[1]*es[2]
   psi=3*r**4+4*a2*r**3+6*a4*r*r+12*a6*r+4*a2*a6-a4*a4
   assert psi==0
   y2=(r-es[0])*(r-es[1])*(r-es[2])
   assert y2>0 and isqrt(y2)**2==y2
   # Translate the order-three point by each rational order-two point.
   # Every X-coordinate divided by A must be a rational square to lift
   # to a point on the genus-two curve, so check all four exact fractions.
   candidates=[Fraction(r,A)]
   for i,e in enumerate(es):
    j,k=[t for t in range(3) if t!=i]
    Xt=Fraction(e)+Fraction((e-es[j])*(e-es[k]),r-e)
    candidates.append(Xt/A)
   assert set(candidates)=={Fraction(i) for i in (-1323,2289,20349,-26607)}
   assert all(x<0 or isqrt(x.numerator)**2!=x.numerator or
              isqrt(x.denominator)**2!=x.denominator for x in candidates)
 return {'q':q,'A':A,'squarefree_A':True,'elliptic_roots':es,
         'S':S,'signed_generators':gen,'ambient_dimension':2*n,
         'equation_rank':len(basis(eqs)),'selmer_dimension':dim,
         'local_images':local,'real_eqs':real_eq,'global_eqs':eqs,
         'torsion_class_masks':torsion,
         'elliptic_torsion_order_gcd':total if dim==2 else None,
         'good_prime_order_witnesses':witness if dim==2 else [],
         'C_rational_points_6_only':dim==2 and total in (4,12)}


def main():
 archive={'scope':'signed squarefree A with 2<=abs(A)<=80, two root triples',
          'results':[],'completed':[]}
 for q in SHAPES:
  for n in range(2,81):
   if not squarefree(n):continue
   for A in (n,-n):
    record=examine(q,A)
    archive['results'].append(record)
    if record['C_rational_points_6_only']:
     archive['completed'].append({'q':q,'A':A})
 assert len(archive['results'])==196
 assert sum(r['selmer_dimension']==2 for r in archive['results'])==60
 assert sum(r['C_rational_points_6_only'] for r in archive['results'])==60
 assert sum(r['elliptic_torsion_order_gcd']==12 for r in archive['results'])==1
 with open(Path(__file__).with_name('rankzero_census.json'),'w') as fd:
  json.dump(archive,fd,indent=2)
 print('Checked 196 squarefree twists; 60 exact rank-zero certificates and complete six-point lists.')
 for q in SHAPES:
  print('q',q,'completed',sum(x['q']==q for x in archive['completed']))
 print('Exceptional Z/2 x Z/6 torsion:',[(r['q'],r['A']) for r in archive['results'] if r['elliptic_torsion_order_gcd']==12])

if __name__=='__main__':main()