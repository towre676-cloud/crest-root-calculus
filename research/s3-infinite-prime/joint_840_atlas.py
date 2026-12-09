"""Exact complete 840-residue census for S3 q=5,9 and both prime-twist signs."""
import math,json,collections
from math import gcd
from verify_s3 import is_prime as isprime
from fast_periodic_rank import rank,QS

P=840
assert all(QS[q][2]==[2,3,5,7] for q in (5,9))


def ls(a,p):
 return 1 if pow(a%p,(p-1)//2,p)==1 else -1

rows=[];signatures=collections.defaultdict(list)
for residue in range(1,P):
 if gcd(residue,P)!=1:continue
 vals=[];k=0
 while len(vals)<2:
  n=residue+k*P
  if n>=11 and isprime(n):vals.append(n)
  k+=1
  assert k<1000,(residue,'no prime representative found')
 p0,p1=vals
 D=[rank(q,p0,sgn) for q in (5,9) for sgn in (1,-1)]
 assert D==[rank(q,p1,sgn) for q in (5,9) for sgn in (1,-1)]
 signature=(residue%8,ls(residue,3),ls(residue,5),ls(residue,7))
 signatures[signature].append((residue,D))
 rows.append({'residue':residue,'prime_witnesses':vals,
              'signature':signature,'selmer_dimensions':D,
              'complete_six_point_flags':[int(x==2) for x in D],
              'number_of_complete_curves':sum(x==2 for x in D)})
assert len(rows)==192 and len(signatures)==32
for sig,items in signatures.items():
 assert len(items)==6, (sig,len(items))
 assert len({tuple(D) for _,D in items})==1,('signature not sufficient',sig)
counts=collections.Counter(r['number_of_complete_curves'] for r in rows)
individual=[sum(row['selmer_dimensions'][i]==2 for row in rows) for i in range(4)]
print('count distribution # complete',sorted(counts.items()))
print('complete count per family',individual,'total',sum(individual))
print('all-four classes',[x['residue'] for x in rows if x['number_of_complete_curves']==4])
summary={'modulus':840,'phi':192,'family_order':['q5,A=+p','q5,A=-p','q9,A=+p','q9,A=-p'],
         'rational_2Selmer_condition':'for p prime coprime 840, Selmer dimension depends only on p mod8 and Legendre(p/3),(p/5),(p/7)',
         'counts_complete_by_number':dict(counts),'counts_complete_by_family':individual,
         'signature_count':len(signatures),'number_of_residue_classes_all_four':counts[4],
         'rows':rows,
         'signature_table':[{'p_mod8':sig[0],'chi3':sig[1],'chi5':sig[2],'chi7':sig[3],
                            'example_residue':items[0][0],
                            'residues':[x for x,_ in items],
                            'selmer_dimensions':items[0][1]} for sig,items in sorted(signatures.items())]}
open('joint_840_atlas.json','w').write(json.dumps(summary,indent=2)+'\n')