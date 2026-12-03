"""Rebuild the rational covering collection, orbit exhaustions and full field census."""
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import argparse,gzip,json
from census import root,survey_dir,census
from rational import solve,sf
from exhaust_height import main as exhaust

def run(job):
    seed,tw,f=job
    ans=solve(f,tw)
    (root/'rational-lists'/f'{seed}_{tw}.json').write_text(json.dumps(ans,separators=(',',':')))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2);args=parser.parse_args()
    jobs={}
    for path in sorted((survey_dir/'full-menu').glob('*.gz')):
        for r in json.load(gzip.open(path)):
            j=r['job'];cs=[1,*r['quadratic_character_discriminants']]
            active={sf(cs[i]) for l in r['global_result']['quotient_layers'] for i,rank in enumerate(l['rank_terms']) if rank[1]}
            if j['fieldMode']=='Q' or len(active)==1:
                tw=next(iter(active),1);jobs[j['seed'],tw]=(j['seed'],tw,j['model']['f'])
    (root/'rational-lists').mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(run,jobs.values()))
    exhaust();census()
    rows=json.loads((root/'census.json').read_text())
    print(Counter((r['mode'],r['status']) for r in rows))
if __name__=='__main__':main()
