#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python - <<'PY'
from basis_witnesses import *
for c in [1,2]:
    assert bounds(elliptic_roots(3,c))['rank_upper']==1
    assert lower(3,c)['rank_lower']==1
b=formal_witness(3,2,1)
orig=next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,1]);assert b==orig
print('base rank, formal logarithms and norm height basis verified')
PY
python fast_content.py 3 2 1
python real_cover.py
python trace_cover.py
python rational_reflection.py
python reflection.py
python reflection_contents.py
python exact_orbit.py
python final_isolation.py
python rational_height.py
python verify83.py
python census_transfer.py
