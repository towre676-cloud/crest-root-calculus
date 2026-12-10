"""Independent exact arithmetic check of effective prime/squarefree twist cutoff.
Reads only frozen height Bezout and atlas signatures; no source producer imports.
"""
import json,math,sys
from pathlib import Path
R=Path(__file__).resolve().parent

def root(n,d):
    lo,hi=0,1<<((n.bit_length()+d-1)//d)
    while hi>lo+1:
        m=(lo+hi)//2
        if pow(m,d)<=n:lo=m
        else:hi=m
    return lo

def run():
    data=json.loads((R/'twist_cutoff_prime_density_4_100.json').read_text())
    height=json.loads((R/'height_oracle_4_100.json').read_text())
    atlas=json.loads((R/'prime_character_atlas_4_100.json').read_text())
    assert len(data['rows'])==len(atlas['rows'])==194
    assert len(height['rows'])==97
    rankone_total=0
    for r in data['rows']:
        q=r['q'];sign=r['sign']
        h=height['rows'][q-4]
        assert h['q']==q
        w=root(16**15*h['C4']**5,18)
        assert w==r['uniform_w_height_upper']
        m=h['m'];rr=h['roots']
        assert (m,rr)==(r['m'],r['roots'])
        F=1
        for ri in rr:F*=max(ri*ri,abs(m*m-ri*ri))
        assert F==r['factor_bound']
        assert F*w**6==r['squarefree_twist_cutoff']
        src=next(a for a in atlas['rows'] if a['q']==q and a['sign']==sign)
        n=int(src['dimensions'].get('2',0))+int(src['dimensions'].get('3',0))
        den=src['signature_count'];g=math.gcd(n,den)
        assert n==r['rank_at_most_one_characters']
        assert den==r['number_of_signatures']
        assert (n//g,den//g)==(r['certified_prime_density_numerator'],r['certified_prime_density_denominator'])
        rankone_total+=n
    assert rankone_total==94061==data['rank_at_most_one_character_signatures']
    assert data['total_character_signatures']==152192
    print('INDEPENDENT PASS 194 twist cutoffs, 97 height roots, 94061 rank<=1 signatures')

if __name__=='__main__':run()