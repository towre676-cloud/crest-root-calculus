#!/usr/bin/env python3
"""Finite, exact Fricke chart optimization of rank<=1 twist cutoff T(q).

A rational scaling of z and y transforms the Fricke partner (q*,m,-A)
into the least-integral-root model (q*,m*,-A), preserving |A| squarefree.
"""
from fractions import Fraction as Q
from math import gcd
import json, csv
from pathlib import Path
HERE=Path(__file__).resolve().parent

def lcm(a,b):return a*b//gcd(a,b)

def roots_rational(q):
    x=[q,(q+3)/(q-1),(q-3)/(q+1)]
    m=1
    for v in x:m=lcm(m,v.denominator)
    assert m>0
    r=[int(v*m) for v in x]
    assert len({x*x for x in r})==3 and all(r)
    return m,r

def cutoff(q,H):
    m,roots=roots_rational(q)
    factor=1
    for r in roots:factor*=max(r*r,abs(m*m-r*r))
    return dict(q=str(q),m=m,roots=roots,H_w=H,factor_bound=factor,cutoff=H**6*factor)

def run():
    data=json.loads((HERE/'fricke_height_4_100.json').read_text())
    with open(HERE.parent/'s3-density-height'/'twist_cutoff_prime_density_4_100.csv',newline='') as f:
        orig={(int(x['q']),int(x['sign'])):x for x in csv.DictReader(f)}
    rows=[]
    for row in data['rows']:
        q=row['q'];qstar=Q(row['fricke_q'])
        direct=cutoff(Q(q),int(row['H_original']))
        partner=cutoff(qstar,int(row['H_fricke']))
        assert direct['cutoff']==int(orig[(q,1)]['squarefree_twist_cutoff'])
        selected='fricke' if partner['cutoff']<direct['cutoff'] else 'original'
        rows.append(dict(q=q,fricke_q=str(qstar),original=direct,fricke=partner,
                         optimal_cutoff=min(direct['cutoff'],partner['cutoff']),selected=selected))
        print('q',q,'selected',selected,'T* / T = ',float(Q(partner['cutoff'],direct['cutoff'])),flush=True)
    result=dict(count=97,improved=sum(r['selected']=='fricke' for r in rows),rows=rows)
    (HERE/'fricke_optimal_twist_cutoffs.json').write_text(json.dumps(result,indent=2)+'\n')
    with open(HERE/'fricke_optimal_twist_cutoffs.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(('q','qstar','T_original','T_fricke','T_optimal','selected'))
        for r in rows:w.writerow((r['q'],r['fricke_q'],r['original']['cutoff'],r['fricke']['cutoff'],r['optimal_cutoff'],r['selected']))
    return result

if __name__=='__main__':run()