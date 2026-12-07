"""Replay all rank upper bounds against the included exact target register."""
from rank_screen import *
r=json.load(gzip.open('targets.json.gz'));out=[]
for j in r:
    if j['complete'] or j['key'] in [[12,-3,-1],[7,-7,-7]]:continue
    s,d,c=j['key'];a,b=bounds(elliptic_roots(s,c)),bounds(elliptic_roots(s,sf(c*d)))
    out.append(dict(key=j['key'],unresolved=len(j['unresolved']),missing_twists=j['missing_twists'],rational=a,twist=b))
    print(j['key'],a['rank_upper'],b['rank_upper'],len(j['unresolved']),flush=True)
assert len(out)==27
assert len([r for r in out if r['rational']['rank_upper']==r['twist']['rank_upper']==1])==7
# JSON normalization converts tuples to lists.
assert json.loads(json.dumps(out))==json.load(open('rank_results.json'))
# original Inert-17 regression
for s,d,c in [(12,-3,-1),(7,-7,1)]:
    assert bounds(elliptic_roots(s,c))['rank_upper']==bounds(elliptic_roots(s,sf(c*d)))['rank_upper']==1
print('27 rank screens and two Inert-17 regressions passed')
