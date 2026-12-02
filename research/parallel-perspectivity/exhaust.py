"""Exhaust all three-center equations on the Q, quadratic and biquadratic menus."""
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
import subprocess
from pathlib import Path
from survey import survey
root=Path(__file__).resolve().parent
# The curve generator has sixteen integer orbit parameters and six signed twist choices.
# Once 96 distinct equations have occurred, the list covers every 32-bit curve seed.
enumerate_js="""
import {job} from './draw.mjs';
const models=new Map(),fields=new Map();
for(let s=0;s<2**32 && models.size<96;s++){
 const j=job(s,4,'superimposed','Q');const k=JSON.stringify(j.model.f);
 if(!models.has(k))models.set(k,j);
}
for(let fs=0;fs<2**32 && fields.size<12;fs++){
 for(const mode of ['quadratic','biquadratic']){
   const j=job(5,fs,'superimposed',mode),k=JSON.stringify(j.field);if(!fields.has(k))fields.set(k,j);
 }
}
const targets=[{fieldMode:'Q',fieldSeed:4},...fields.values()];
console.log(JSON.stringify(targets.map(k=>[...models.values()].map(m=>job(m.seed,k.fieldSeed,'superimposed',k.fieldMode)))));
"""
def run_one(j):
    return survey(j,1)


def main():
    groups=json.loads(subprocess.check_output(['node','--input-type=module','-e',enumerate_js],cwd=root))
    assert len(groups)==13 and all(len(g)==96 for g in groups)
    out=root/'full-menu';out.mkdir(exist_ok=True)
    stats=[];index=[]
    # Processes isolate the PARI stacks and each complete case is independently replayable.
    with ProcessPoolExecutor(max_workers=4) as workers:
        for i,jobs in enumerate(groups):
            rows=list(workers.map(run_one,jobs,chunksize=2))
            assert len({tuple(r['job']['model']['f']) for r in rows})==96
            field=jobs[0]['field']
            assert all(r['job']['field']==field for r in rows)
            closed=sum(r['global_result']['status']=='complete' for r in rows)
            stat=dict(field=field,fieldMode=jobs[0]['fieldMode'],fieldSeed=jobs[0]['fieldSeed'],
                      tested=len(rows),complete=closed,open=len(rows)-closed,
                      elliptic_layers=sum(len(r['global_result']['quotient_layers']) for r in rows))
            stats.append(stat)
            filename=f'field-{i:02d}.json.gz'
            with (out/filename).open('wb') as target:
                with gzip.GzipFile(filename='',mode='wb',fileobj=target,mtime=0) as stream:
                    stream.write(json.dumps(rows,separators=(',',':')).encode())
            for r in rows:
                j=r['job'];g=r['global_result']
                index.append(dict(field=field,f=j['model']['f'],seed=j['seed'],fieldSeed=j['fieldSeed'],
                                  status=g['status'],total=g.get('total'),height=g.get('abscissa_height_bound'),
                                  projections=g['complete_projections'],file=filename))
            print(f"{i+1}/13 field menus completed, {closed}/96 closed",flush=True)
    (out/'index.json').write_text(json.dumps(index,separators=(',',':'))+'\n')
    (out/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
    print('Total',sum(s['complete'] for s in stats),'complete out of',len(index),flush=True)

if __name__=='__main__':main()
