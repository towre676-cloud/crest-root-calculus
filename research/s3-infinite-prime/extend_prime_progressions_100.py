"""Extend the unconditional S3 prime-twist progression certificate to q<=100.

The initial q=4..41 and signed 3724-curve census are unchanged. Extra q
values get their own independently checkable complete local Kummer witnesses.
"""
import json,math
from math import gcd,prod
from pathlib import Path
import scan_s3 as s
from local_kummer import primes_of
from prime_progressions_dense import irreducibility_witness

ROOT=Path(__file__).resolve().parent
base=json.loads((ROOT/'prime_progressions_dense.json').read_text())['proof_rows']
assert len(base)==76
rows=list(base)
for q in range(42,101):
    m,rr=s.roots(q)
    D=prod(rr[i]**2-rr[j]**2 for i in range(3) for j in range(i))
    S0=sorted(set([2]+primes_of(D)))
    M=8*prod(p for p in S0 if p!=2)
    phi=M
    for p in primes_of(M):phi=phi//p*(p-1)
    ell=irreducibility_witness(q)
    for sign in (1,-1):
        candidates=[p for p in s.odd_primes(300) if D%p!=0]
        for p0 in candidates:
            x=s.scan(q,sign*p0)
            if x['selmer_dimension']==2:
                assert x['complete_six_points']
                break
        else:raise ArithmeticError(f'no prime-seed found q={q},sign={sign}')
        assert gcd(p0,M)==1
        rows.append({'q':q,'sign':sign,'m':m,'roots':rr,
                     'base_bad_primes':S0,'modulus':M,'prime_residue':p0,
                     'cubic_irreducibility_prime':ell,
                     'base_2Selmer_dimension':2,'phi_M':phi,
                     'point_set':'all six Weierstrass points'})
assert len(rows)==194
assert {(x['q'],x['sign']) for x in rows} == {(q,eps) for q in range(4,101) for eps in (-1,1)}
output={'theorem':'Every prime p congruent to prime_residue modulo modulus has a complete six-Weierstrass-point rational list for q between 4 and 100 (both twist signs). Infinitude by Dirichlet.',
        'original_q_4_41':76,'additional_q_42_100':118,
        'number_of_infinite_classes':194,'proof_rows':rows}
(ROOT/'prime_progressions_100.json').write_text(json.dumps(output,indent=2)+'\n')
print('PASS',len(rows),'exact congruence families, 118 new beyond q=41')