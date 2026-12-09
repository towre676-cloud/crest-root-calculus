"""Find one explicit prime progression proving many S3 point lists at once."""
from fast_periodic_rank import rank,QS
from math import isqrt,gcd,lcm,prod
from pathlib import Path
import json,time

def primes(limit):
 for n in range(3,limit+1,2):
  if all(n%d for d in range(3,isqrt(n)+1,2)):yield n

start=time.monotonic();hits=[]
for p in primes(500):
 completed=[]
 for q,(r,D,S) in QS.items():
  if D%p==0:continue
  for sign in (1,-1):
   if rank(q,p,sign)==2:completed.append((q,sign))
 hits.append((len(completed),p,completed))
 if len(completed)>=28:
  print('candidate',p,'covers',len(completed),'elapsed',round(time.monotonic()-start,1),flush=True)
hits.sort(key=lambda a:(-a[0],a[1]))
best=[]
for count,p,completed in hits[:12]:
 M=lcm(*(8*prod(t for t in QS[q][2] if t!=2) for q,_ in completed))
 assert gcd(M,p)==1
 best.append({'prime_seed':p,'family_count':count,'joint_modulus':str(M),
              'joint_modulus_digits':len(str(M)),
              'families':[list(x) for x in completed]})
Path('simultaneous_prime_ladders.json').write_text(json.dumps({'search_bound':500,'top':best,
                                  'all_seed_counts':[[a,b] for a,b,_ in hits]},indent=2)+'\n')
print('DONE',len(hits),'prime seeds; top',[(a,b) for a,b,c in hits[:12]],
      'elapsed',round(time.monotonic()-start,1),flush=True)