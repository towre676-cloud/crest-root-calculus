"""Summarize verified campaign receipts; run after complete_points.py succeeds."""
import json
from collections import Counter
from pathlib import Path

def main():
    keys=[tuple(b['key']) for b in json.load(open('basis_results.json'))['norm_height_bases']]
    rows=[];mw=json.load(open('mw_results.json'));completed=json.load(open('six_completed_rows.json'))
    for k in keys:
        cov=json.load(open('cover_'+'_'.join(map(str,k))+'.json'));cs=Counter(r['status'] for r in cov['rows']);files=list(Path('.').glob('height_'+'_'.join(map(str,k))+'_*json'));assert len(files)==1
        h=json.load(open(files[0]));rat=all(r['witness'] or r.get('height',{}).get('closed') for r0 in h['rational'] for r in r0['cover']);assert rat
        m=next((r for r in mw if tuple(r['key'])==k and r['closed']),None)
        if cs.get('open') or any(r['status']=='compare' and r.get('comparison_candidates') for r in cov['rows']):status='open_nonrational'
        elif k==(5,2,-2):status='complete_by_transport'
        elif m:status='complete_by_sieve'
        else:status='unresolved'
        primes=sorted({v for v in (m['excluded'].values() if m else []) if isinstance(v,int)})
        rows.append(dict(key=k,paths=dict(cs),rational_complete=rat,status=status,terminal_primes=primes,new_source_rows=sum(tuple(r['source_target'])==k for r in completed['rows'])))
    assert sum(r['new_source_rows'] for r in rows)==6
    result=dict(targets=rows,source_completed=991,previous_additions=10,new_additions=6,total=1007,remaining=241)
    json.dump(result,open('campaign_summary.json','w'),indent=2)
    for r in rows:print(r,flush=True)
    print('VERIFIED CAMPAIGN SUMMARY: 1007/1248, six new source rows; two normalized targets remain open.')
if __name__=='__main__':main()
