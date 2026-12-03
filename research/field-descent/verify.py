"""Independent source-equation checks and bounded rational search in the sextic chart."""
import json,gzip
from collections import Counter
from fractions import Fraction
from census import root,survey_dir,Field,Model,points
from orbit_height import orbit_input
from rational import p,x

def verify():
    rows=json.loads((root/'census.json').read_text())
    source={};stats=Counter();count=0
    for path in sorted((survey_dir/'full-menu').glob('*.gz')):
        for r in json.load(gzip.open(path)):
            j=r['job'];source[tuple(j['field']),tuple(j['model']['f'])]=r
    assert len(source)==len(rows)==len({(tuple(r['field']),tuple(r['f'])) for r in rows})==1248
    fields={ff:Field(list(ff)) for ff,_ in source}
    for row in rows:
        key=(tuple(row['field']),tuple(row['f']));old=source[key]
        if row['status']!='complete':
            assert old['global_result']['status']=='open'
            continue
        K=fields[key[0]];m=Model(K,{'f':row['f']})
        actual=set(map(tuple,row['affine_points']))
        abscissae={a for a,b in actual}
        parsed=[K.element(v) if 'v' not in v else K.p.Mod(K.p(v),K.pol) for v in abscissae]
        assert actual==points(pt for v in parsed for pt in m.direct(v))
        assert len(actual)+1==row['total'] and set(map(tuple,old['bounded']['points'])).issubset(actual)
        if old['global_result']['status']=='complete':
            assert actual==set(map(tuple,old['global_result']['affine_points']))
        stats[row['method']]+=1
    base={r['seed']:r['f'] for r in rows if r['mode']=='Q'}
    for file in sorted((root/'rational-lists').glob('*.json')):
        j=json.loads(file.read_text())
        if j['unresolved'] and not j.get('exhausted_height'):continue
        seed=int(file.stem.split('_')[0]);f=base[seed];s=orbit_input(tuple(f));tw=j['twist']
        sextic=p.subst(p.Polrev(f),x,1/(x-s))*(x-s)**6*tw
        expected=set(map(Fraction,j['finite_x']))
        for v,w in p.hyperellratpoints(sextic,256):
            if v!=s:assert Fraction(str(1/(v-s))) in expected
        count+=1
    print(dict(stats),'complete rational covering records independently searched through height 256:',count)

if __name__=='__main__':verify()
