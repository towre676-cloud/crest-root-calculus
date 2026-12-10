#!/usr/bin/env python3
"""Independently collate the complete q=4 rank<=1 exclusion receipts.

Dependencies: standard-library only. Requires both C++ implementations' outputs,
plus independently certified inherited 2-Selmer rows and Bezout height ceiling.
This does not reprove the inherited full local 2-Selmer rank bound.
"""
from __future__ import annotations
import argparse, hashlib, json, math, re
from pathlib import Path

HERE=Path(__file__).resolve().parent
BLOCKS=[(1,150000,56768,34597),(150001,300000,170940,103980),
        (300001,450000,285272,173345),(450001,638822,522292,317770)]
PRIMES=[83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,
        167,173,179,181,191,193,197,199]
RX=re.compile(r'(?:INDEPENDENT )?RESULT B=(\d+).*?A=(\d+).*?bstart=(\d+) bend=(\d+).*?terminal_pairs=(\d+) gcd_primitive=(\d+) rational_nonbranch=(\d+)')

def sha256(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def squarefree(n):
    n=abs(n)
    if n<2:return False
    for p in range(2,math.isqrt(n)+1):
        if n%(p*p)==0:return False
    return True

def verify(logdir, inherited, *, allow_pending=False):
    logdir, inherited=Path(logdir),Path(inherited)
    cases=[int(v) for v in (logdir/'q4_rankone_cases.txt').read_text().split()]
    assert len(cases)==len(set(cases))==54
    assert all(2<=abs(A)<=80 and squarefree(A) for A in cases)
    data=json.loads((inherited/'s3_census.json').read_text())
    assert data['count']==3724
    rows=data['records']
    wanted={d['A'] for d in rows if d['q']==4 and d['selmer_dimension']==3}
    assert wanted==set(cases)
    mirror={d['A'] for d in rows if d['q']==15 and d['selmer_dimension']==3}
    assert mirror=={-A for A in cases},'Fricke twist sign relation'
    height_file= (inherited/'height_oracle_4_100.json') if (inherited/'height_oracle_4_100.json').is_file() else (inherited/'height_oracle_4_4.json')
    hdata=json.loads(height_file.read_text())
    cert=next(r for r in hdata['rows'] if r['q']==4)
    assert cert['m']==15 and cert['roots']==[60,35,3]
    assert cert['C4']==193645996440583530 and cert['height_upper']==9582335
    C=int(cert['C4'])
    assert cert['height_upper']**18<=15**18*16**15*C**5<(cert['height_upper']+1)**18
    B=638822
    assert B**18<=16**15*C**5<(B+1)**18
    assert cert['height_upper']==15*B+5
    block_out=[]; pending=[]
    for i,(lo,hi,expected_mod,expected_primitive) in enumerate(BLOCKS):
        result={'first':lo,'last':hi,'B':hi,'expected_modular':expected_mod,
                'expected_primitive':expected_primitive}
        for impl,filename in [('trie',f'q4_{i}.log'),('direct',f'q4_ind_{i}.log')]:
            path=logdir/filename
            if not path.exists() or not path.read_text().strip():
                if allow_pending:
                    pending.append(filename);continue
                raise AssertionError(f'Missing complete checker log {filename}')
            raw=path.read_text()
            matching=[line for line in raw.splitlines() if line.startswith('RESULT B=') or line.startswith('INDEPENDENT RESULT B=')]
            assert len(matching)==1,(filename,matching)
            fields={k:int(v) for k,v in re.findall(r'([A-Za-z_]+)=(\d+)',matching[0])}
            b,a,start,end,mod,prim,hits=[fields[k] for k in ('B','A','bstart','bend','terminal_pairs','gcd_primitive','rational_nonbranch')]
            assert (b,a,start,end,mod,prim,hits)==(hi,54,lo,hi,expected_mod,expected_primitive,0),filename
            assert 'NONBRANCH' not in raw,filename
            if impl=='trie':
                line=next(x for x in raw.splitlines() if x.startswith('primes:'))
                assert list(map(int,line.split(':')[1].split()))==PRIMES
            result[impl+'_sha256']=sha256(path)
        block_out.append(result)
    assert BLOCKS[0][0]==1 and BLOCKS[-1][1]==B
    assert all(BLOCKS[i][1]+1==BLOCKS[i+1][0] for i in range(len(BLOCKS)-1))
    total_mod=sum(x[2] for x in BLOCKS)
    total_primitive=sum(x[3] for x in BLOCKS)
    assert (total_mod,total_primitive)==(1035272,629692)
    if pending and not allow_pending:raise AssertionError(pending)
    result=dict(status='COMPLETE_TWO_IMPLEMENTATIONS' if not pending else 'PRIMARY_COMPLETE_INDEPENDENT_PENDING',
                scope='C_A:y^2=A(z^2-3600)(z^2-1225)(z^2-9), 54 signed-squarefree A from inherited dimension-three 2-Selmer table',
                proof_ingredients=['inherited complete local 2-Selmer upper bound rank<=1',
                                   'inherited explicit Sylvester-Bezout 638822 abscissa ceiling',
                                   'exact rational S3 fundamental domain 0<z/15<=1',
                                   '24 necessary finite-field quadratic-character conditions',
                                   'two exact-arithmetic exhaustive full-height sweeps',
                                   'q*=15 Fricke Q-isomorphism with A->-A'],
                remaining_trust=['earlier rank/descent certificates','earlier height inequality theorem',
                                 'explicit S3/Fricke isomorphism theorem'],
                q=4,q_fricke=15,r=[60,35,3],m=15,height_bound_w=B,
                rank_le_one_twists=cases,twist_count=len(cases),
                per_block=block_out,modular_survivors=total_mod,primitive_candidates=total_primitive,
                nonbranch_points=0,
                complete_new_labeled_lists=108 if not pending else None,
                prior_completed_labeled_lists=1251,
                new_total_completed_labeled_lists=1359 if not pending else None,
                unclosed_selmer_dim3=1393 if not pending else None,
                pending_independent_logs=pending,
                input_sha256={name:sha256(logdir/name) for name in ['q4_rankone_cases.txt',
                    'verify_q4_rankone_sieve.cpp','verify_q4_independent.cpp']},
                inherited_sha256={'s3_census.json':sha256(inherited/'s3_census.json'),height_file.name:sha256(height_file)})
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--logdir',type=Path,default=HERE)
    parser.add_argument('--inherited',type=Path,default=HERE.parent/'CrestRoot-S3-Density-Height')
    parser.add_argument('--allow-pending',action='store_true')
    parser.add_argument('--output',type=Path,default=HERE/'q4_exhaustive_receipt.json')
    args=parser.parse_args()
    result=verify(args.logdir,args.inherited,allow_pending=args.allow_pending)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print('CERTIFICATE',result['status'],'modular',result['modular_survivors'],'primitive',result['primitive_candidates'],
          'pending',result['pending_independent_logs'])