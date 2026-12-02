"""Deterministic rectangular campaign, plus the two previously reported controls."""
import json
import subprocess
from pathlib import Path
from survey import survey

root=Path(__file__).resolve().parent
def make_job(seed,fs,mode,fmode,deg=2,g=2):
    raw=subprocess.check_output(['node',str(root/'make-job.mjs'),str(seed),str(fs),mode,fmode,str(deg),str(g)])
    return json.loads(raw)
def check_case(job,H):
    data=survey(job,H)
    assert data['bounded']['direct_and_all_projections_agree']
    return data
def main():
    out=root/'receipts';out.mkdir(exist_ok=True)
    names=set()
    rows=[]
    samples={}
    spec=[(s,4,m,field,3,2) for s in range(16) for m in ('blind','superimposed')
          for field in ('Q','quadratic','biquadratic','eisenstein')]
    spec += [(s,4,'blind',field,3,2) for s in (3729,5241) for field in ('Q','quadratic','biquadratic','eisenstein')]
    spec += [(0,4,'blind','quadratic',3,g) for g in (3,4,5)]
    for s,fs,m,field,deg,g in spec:
        j=make_job(s,fs,m,field,deg,g);res=check_case(j,1)
        id=f'{m}-{s}-{field}-{g}'
        assert id not in names;names.add(id)
        result=res['global_result'];b=res['bounded']
        row=dict(id=id,seed=s,fieldSeed=fs,mode=m,fieldMode=field,genus=g,field=j['field'],f=j['model']['f'],pencils=j['pencils'],
                 visited=b['abscissae'],finite_box_points=len(b['points']),status=result['status'],
                 directions=result.get('liftable_centers',0),complete_projections=result.get('complete_projections',0),
                 total=result.get('total'),height=result.get('abscissa_height_bound'))
        rows.append(row)
        samples[id]=res
    plane={'field':[2,0,0,1],'model':{'F':[[-1,0,0,1],[[0,-1]],[0],[-1]]},'pencils':[[-1,1],[0,2],[1,3]]}
    samples['plane-cubic-field']=check_case(plane,1)
    for k,r in samples.items():
        (out/(k+'.json')).write_text(json.dumps(r,indent=2)+'\n')
    (out/'campaign.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
    print(json.dumps(dict(seeded=len(rows),complete=sum(r['status']=='complete' for r in rows),
                       open=sum(r['status']=='open' for r in rows),box_inputs=sum(r['visited'] for r in rows),
                       plane_example=samples['plane-cubic-field']['bounded']['abscissae'])))
if __name__=='__main__':main()
