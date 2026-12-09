"""Independent full local 2-Selmer and second-prime replay for q=42..100.

Does not reassign baseline q4..41; calls the previous independent full
local-image checker and checks exact row-by-row prime congruence transfers.
"""
import json,sys
from pathlib import Path
from verify_dense_progressions import verify_row

ROOT=Path(__file__).resolve().parent
allrows=json.loads((ROOT/'prime_progressions_100.json').read_text())['proof_rows']
original=json.loads((ROOT/'prime_progressions_dense.json').read_text())['proof_rows']
assert allrows[:76]==original
assert len(allrows)==194
qlo=int(sys.argv[1]) if len(sys.argv)>1 else 42
qhi=int(sys.argv[2]) if len(sys.argv)>2 else 100
out=[]
for r in allrows[76:]:
    if not qlo<=r["q"]<=qhi:continue
    assert r['q']>=42 and r['q']<=100
    out.append(verify_row(r))
    print("REPLAYED",r["q"],r["sign"],r["prime_residue"],flush=True)
assert len(out)==2*(qhi-qlo+1) and all(x['selmer_constraints_transfer'] for x in out)
(ROOT/f'extended_progressions_replay_{qlo}_{qhi}.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS',len(out),'rows q=',qlo,'..',qhi,'independent full local ranks + second-prime transports')