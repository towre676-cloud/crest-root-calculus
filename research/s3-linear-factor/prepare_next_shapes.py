from pathlib import Path
import json,csv,math
from fractions import Fraction as F
from math import gcd
ROOT=Path(__file__).resolve().parent
SOURCE=(ROOT/'CrestRoot-S3')
if SOURCE.is_dir():
    CENSUS=SOURCE/'s3-density-height/s3_census.json'
    FRICKE=SOURCE/'s3-belyi/fricke_height_4_100.csv'
else:
    CENSUS=ROOT.parent/'s3-density-height/s3_census.json'
    FRICKE=ROOT.parent/'s3-belyi/fricke_height_4_100.csv'
census=json.loads(CENSUS.read_text())['records']
fricke={int(r['q']):r for r in csv.DictReader(open(FRICKE))}
def prepare(q):
 row=fricke[q]; mode=row['selected'];w=F(row['qstar']) if mode=='fricke' else F(q)
 rat=[w,(w+3)/(w-1),(w-3)/(w+1)]
 m=math.lcm(*(x.denominator for x in rat)); roots=[int(x*m) for x in rat]
 assert roots[0]>m and roots[1]>m and 0<roots[2]<m
 A0=sorted(set(r['A'] for r in census if r['q']==q and r['selmer_dimension']==3))
 A=sorted((-a if mode=='fricke' else a for a in A0))
 outfile=ROOT/f'q{q}_{mode}_rankone.txt';outfile.write_text('\n'.join(map(str,A))+'\n')
 pairs=[i for i,r in enumerate(roots) if r>m]
 alpha_beta=[(m//gcd(m,r),r//gcd(m,r)) for r in roots]
 pairs=sorted(pairs,key=lambda i:alpha_beta[i][0]*alpha_beta[i][1],reverse=True)
 return dict(q=q,chart=str(w),mode=mode,B=int(row['H_optimal']),m=m,roots=roots,
             selmer_three=len(A),twists=A,source_twists=A0,casefile=outfile.name,pairs=pairs)
if __name__=='__main__':
 qs=[8,11,12,13,17,18,21,27]
 conf=[prepare(q) for q in qs];(ROOT/'next_shapes.json').write_text(json.dumps(conf,indent=2)+'\n')
 for r in conf:print(r['q'],r['chart'],r['mode'],'B',r['B'],'m',r['m'],'roots',r['roots'],'A',r['selmer_three'],'pairs',r['pairs'])
