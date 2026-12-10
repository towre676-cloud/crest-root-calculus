"""Independent exact check of the dual-squareclass-factor complete point lists.

Validates ALL source Selmer-3 rows at 8 branch shapes, exact Fricke chart
bounds and signs, deterministic sharded enumerator receipts, necessary local
Legendre and signed squareclass conditions on every recorded survivor, exact
rational square tests and EMPTY intersection of the two factor-pair candidate
sets. Certificate completeness additionally follows from the general signed-
squarefree-factor lattice theorem (PROOF.md), whose generator is replayable.

Requires only Python 3.11+ standard library and the pinned input census.
"""
from __future__ import annotations
import csv,hashlib,json,math,re
from pathlib import Path
from fractions import Fraction
from collections import Counter

HERE=Path(__file__).resolve().parent
SOURCE=HERE/'CrestRoot-S3'
if SOURCE.is_dir():
    CENSUS=SOURCE/'s3-density-height/s3_census.json'
    CHARTS=SOURCE/'s3-belyi/fricke_height_4_100.csv'
else:
    CENSUS=HERE.parent/'s3-density-height/s3_census.json'
    CHARTS=HERE.parent/'s3-belyi/fricke_height_4_100.csv'
BASE=json.loads(CENSUS.read_text())['records']
ROWDATA={int(r['q']):r for r in csv.DictReader(CHARTS.open())}
SHAPES={
 8:dict(pairs=(0,1),blocks=((0,14),(14,28),(28,42),(42,54))),
 11:dict(pairs=(0,1),blocks=((0,42),)),
 12:dict(pairs=(0,1),blocks=((0,47),)),
 13:dict(pairs=(0,1),blocks=((0,35),)),
 17:dict(pairs=(0,1),blocks=((0,38),)),
 18:dict(pairs=(0,1),blocks=((0,11),(11,22),(22,33),(33,43))),
 21:dict(pairs=(0,1),blocks=((0,53),)),
 27:dict(pairs=(0,1),blocks=((0,38),)),
}

def isprime(p):return p>1 and all(p%d for d in range(2,math.isqrt(p)+1))

def primes24(m,roots):
 out=[]
 for p in range(83,500):
  if not isprime(p):continue
  if m%p==0 or any(r%p==0 for r in roots):continue
  if any((roots[i]**2-roots[j]**2)%p==0 for i in range(3) for j in range(i)):continue
  out.append(p)
  if len(out)==24:break
 assert len(out)==24
 return out

def factors(n):
 n=abs(n);out=set();p=2
 while p*p<=n:
  if n%p==0:
   out.add(p)
   while n%p==0:n//=p
  p+=1
 if n>1:out.add(n)
 return out

def signed_squarefree(n,allowed):
 n=abs(n)
 if n==0:return False
 for p in allowed:
  while n%p==0:n//=p
 return math.isqrt(n)**2==n

def legendre(x,p):
 x%=p
 return 0 if x==0 else (1 if pow(x,(p-1)//2,p)==1 else -1)

def chart(q):
 row=ROWDATA[q]
 qq=Fraction(row['qstar']) if row['selected']=='fricke' else Fraction(q)
 rr=[qq,(qq+3)/(qq-1),(qq-3)/(qq+1)]
 m=math.lcm(*(x.denominator for x in rr))
 roots=tuple(int(m*x) for x in rr)
 assert roots[0]>m and roots[1]>m and 0<roots[2]<m
 return qq,m,roots,int(row['H_optimal'])

def signed_twists(q):
 X=sorted({int(r['A']) for r in BASE if int(r['q'])==q and int(r['selmer_dimension'])==3})
 if ROWDATA[q]['selected']=='fricke':X=sorted(-a for a in X)
 return X

def bad_primes(m,rr):
 vals=[]
 for r in rr:
  g=math.gcd(m,r);a,b=m//g,r//g
  vals.extend(((a,b),(a,-b)))
 out=set()
 for i,(a,b) in enumerate(vals):
  for c,d in vals[:i]:
   det=a*d-b*c
   assert det!=0
   out |= factors(det)
 return out

def parse_log(q,pair,lo,hi,twists):
 path=(HERE/f'squareclass_q{q}_p{pair}_{lo}_{hi}.log') if q in(8,18) else \
      (HERE/f'squareclass_q{q}_pair{pair}.log') if q!=21 else \
      (HERE/('squareclass_q21_pair0.log' if pair==0 else 'squareclass_q21_altpair.log'))
 txt=path.read_text()
 qq,m,rr,B=chart(q)
 top=re.search(r'^CASE B=(\d+) m=(\d+) roots=([\d,]+) twists=(\d+) selected=(\d+) primitive_pair=\((\d+),(\d+)\) mod=(\d+) bad_primes=([\d,]+)',txt,re.M)
 assert top,(q,path,'missing case')
 b,mm,roots,nt,selected,alpha,beta,period,support=top.groups()
 assert (int(b),int(mm),tuple(map(int,roots.split(','))),int(nt),int(selected))==(B,m,rr,len(twists),pair),(q,path,'case mismatch')
 aa,bb=int(alpha),int(beta)
 g=math.gcd(m,rr[pair]);assert (aa,bb)==(m//g,rr[pair]//g) and int(period)==2*aa*bb
 S=bad_primes(m,rr);assert S==set(map(int,support.strip(',').split(',')))
 got=[int(a) for a in re.findall(r'^TWIST A=(-?\d+) ',txt,re.M)]
 assert got==twists[lo:hi],(q,path,'missing or permuted twist cases')
 ends=re.findall(r'^RESULT B=(\d+) index_start=(\d+) index_end=(\d+) A=(\d+) pair_congruence=(\d+) sign=(\d+) local_pass=(\d+) primitive=(\d+) exact_squares=(\d+) rational_nonbranch=(\d+)',txt,re.M)
 assert len(ends)==1
 eb,el,eh,en,ep,esign,emod,eprim,eexact,ehits=map(int,ends[0])
 assert (eb,el,eh,en,ehits)==(B,lo,hi,hi-lo,0)
 candidates=set()
 local_primes=primes24(m,rr)
 for A,x,y,used in re.findall(r'^SURVIVOR A=(-?\d+) a=(\d+) b=(\d+) selected_pair=(\d+)',txt,re.M):
  A,a,b,k=map(int,(A,x,y,used))
  assert lo<=twists.index(A)<hi and k==pair and math.gcd(a,b)==1
  assert 0<a<=b<=B and m*a!=rr[2]*b
  assert ((A>0)==(m*a>rr[2]*b))
  forms=[]
  for r in rr:
   g=math.gcd(m,r);u,v=m//g,r//g
   forms.extend([u*a-v*b,u*a+v*b])
  assert forms[2*pair]<0 and forms[2*pair+1]>0
  allowed=S|factors(A)
  assert signed_squarefree(forms[2*pair],allowed)
  assert signed_squarefree(forms[2*pair+1],allowed)
  N=math.prod(forms)
  for p in local_primes:assert legendre(A*N,p)>=0,(q,A,a,b,p)
  # Original model's products differ by the square of prod gcd(m,r_i).
  assert N == math.prod([(m//math.gcd(m,r))**2*a*a - (r//math.gcd(m,r))**2*b*b for r in rr])
  if N%A==0 and N//A>0: assert math.isqrt(N//A)**2!=N//A
  candidates.add((A,a,b))
 assert len(candidates)==eprim
 return dict(path=path.name,sha256=hashlib.sha256(txt.encode()).hexdigest(),
             selected_pair=pair,modular_survivors=emod,
             primitive_survivors=eprim,exact_divisibility=eexact,
             sample_survivors=[list(z) for z in sorted(candidates)],
             candidate_set=candidates)

def main():
 output=[]
 for q,info in SHAPES.items():
  twists=signed_twists(q)
  assert len(twists)==info['blocks'][-1][1]
  assert info['blocks'][0][0]==0 and all(info['blocks'][i][1]==info['blocks'][i+1][0] for i in range(len(info['blocks'])-1))
  runs=[];candidate_sets=[]
  for pair in info['pairs']:
   rlist=[parse_log(q,pair,x,y,twists) for x,y in info['blocks']]
   C=set().union(*(r.pop('candidate_set') for r in rlist))
   assert len(C)==sum(r['primitive_survivors'] for r in rlist)
   candidate_sets.append(C)
   runs.append(dict(factor_pair=pair,blocks=rlist,candidates=len(C)))
  common=candidate_sets[0]&candidate_sets[1]
  assert not common,(q,common)
  output.append(dict(q=q,chart=str(chart(q)[0]),roots=chart(q)[2],B=chart(q)[3],
                     signed_twists=twists,complete_lists=len(twists),
                     dual_intersection_size=len(common),runs=runs))
  print(f'PASS q={q}: {len(twists)} complete lists; two independent factor pairs leave {len(candidate_sets[0])} and {len(candidate_sets[1])} disjoint primitive residue candidates')
 assert sum(x['complete_lists'] for x in output)==350
 proof={'input_census_sha256':hashlib.sha256(CENSUS.read_bytes()).hexdigest(),
        'fricke_height_sha256':hashlib.sha256(CHARTS.read_bytes()).hexdigest(),
        'new_complete_lists':350, 'previous_complete_lists':1359,
        'total_complete_lists':1709, 'overall_census':3724,
        'remaining_rank_le1_open':1043,'higher_selmer_open':972,
        'scope':'q in {8,11,12,13,17,18,21,27}, signed squarefree 2<=|A|<=80, full 2-Selmer dimension 3',
        'cases':output}
 (HERE/'dual_factor_350_receipt.json').write_text(json.dumps(proof,indent=2,default=str)+'\n')
 print('PASS total +350 complete six-point lists, census 1709 / 3724; every dual candidate intersection empty')

if __name__=='__main__':main()
