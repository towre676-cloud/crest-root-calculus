"""Uniform effective no-nonbranch cutoff for signed squarefree twists.

For each q, B=floor((16^15*C4^5)^(1/18)) bounds H(w) when
rank E_q^A(Q)<=1. Every rational nonbranch point has a representative
w=a/b in [0,1] with 0<a<=b<=B and A divides nonzero N(a,b).
Bound |N| <= B^6 * prod max(r_i^2, abs(m^2-r_i^2)).
"""
import csv,json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def isqrt_n(n,k):
    lo=0;hi=1<<((n.bit_length()+k-1)//k)
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**k<=n:lo=mid
        else:hi=mid
    return lo

def run():
    height=json.loads((ROOT/'height_oracle_4_100.json').read_text())
    atlas=json.loads((ROOT/'prime_character_atlas_4_100.json').read_text())
    dens={(r['q'],r['sign']):r for r in atlas['rows']}
    rows=[]
    for r in height['rows']:
        q=r['q'];m=r['m'];roots=r['roots']
        B=isqrt_n(16**15*r['C4']**5,18)
        F=math.prod(max(t*t,abs(m*m-t*t)) for t in roots)
        threshold=F*B**6
        assert B>=1 and threshold>0
        for sign in (1,-1):
            d=dens[q,sign];c=d['dimensions']
            rank0=int(c.get('2',0));rank1=int(c.get('3',0))
            num=rank0+rank1;den=d['signature_count']
            factor=math.gcd(num,den)
            rows.append(dict(q=q,sign=sign,roots=roots,m=m,
                             uniform_w_height_upper=B,
                             squarefree_twist_cutoff=threshold,
                             factor_bound=F,
                             rankzero_characters=rank0,
                             rank_at_most_one_characters=num,
                             number_of_signatures=den,
                             certified_prime_density_numerator=num//factor,
                             certified_prime_density_denominator=den//factor))
    assert len(rows)==194
    stats=[(r['rank_at_most_one_characters']/r['number_of_signatures'],r['q'],r['sign']) for r in rows]
    worst=min(stats)
    assert worst==(127/512,83,1),worst
    result=dict(statement='If signed squarefree integer A has Sel2(E(q,A)) dimension <=3 and |A|>squarefree_twist_cutoff, then all rational points on C(q,A) are its six Weierstrass points.',
                prime_density_statement='For primes p in the corresponding signed family, the table gives the natural density of primes whose Sel2 dimension <=3, each of which yields complete six-point lists for all p above the explicit cutoff. Actual complete-point-list density can be larger.',
                total_character_signatures=atlas['signature_total'],
                rank_at_most_one_character_signatures=sum(r['rank_at_most_one_characters'] for r in rows),
                minimum_density={'q':83,'sign':1,'numerator':127,'denominator':512},
                rows=rows)
    (ROOT/'twist_cutoff_prime_density_4_100.json').write_text(json.dumps(result,indent=1)+'\n')
    with (ROOT/'twist_cutoff_prime_density_4_100.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['q','sign','r1','r2','r3','m','max_H_w','factor_bound','squarefree_twist_cutoff','count_rank0_signatures','count_rank_le1_signatures','total_signatures','rank_le1_prime_density_fraction'])
        for r in rows:
            w.writerow([r['q'],r['sign'],*r['roots'],r['m'],r['uniform_w_height_upper'],r['factor_bound'],r['squarefree_twist_cutoff'],r['rankzero_characters'],r['rank_at_most_one_characters'],r['number_of_signatures'],f"{r['certified_prime_density_numerator']}/{r['certified_prime_density_denominator']}"])
    print('CERTIFIED',len(rows),'signed q-shapes;',result['rank_at_most_one_character_signatures'],'of',result['total_character_signatures'],'rank<=1 signatures; minimum',worst)
    for q in (5,7,13,23,83):
        r=next(t for t in rows if t['q']==q and t['sign']==1)
        print('q',q,'B_w',r['uniform_w_height_upper'],'cutoff',r['squarefree_twist_cutoff'],'density',f"{r['certified_prime_density_numerator']}/{r['certified_prime_density_denominator']}")
    return result

if __name__=='__main__':run()