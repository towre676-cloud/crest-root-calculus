"""Combine rational covering witnesses, character descent and orbit height bounds."""
from pathlib import Path
from collections import Counter
import gzip,json,sys
from functools import lru_cache
from math import gcd,lcm
from fractions import Fraction
from sympy import integer_nthroot
root=Path(__file__).resolve().parent
survey_dir=root.parent/'parallel-perspectivity'
sys.path.insert(0,str(survey_dir))
from survey import Field,Model,points
from rational import p,sf
from seed_closure import TARGETS,transfer
from orbit_height import height_result
from torsion_fibres import exceptional

@lru_cache(None)
def reductions(poly,cs,dcurve):
    g=0;proof=[]
    for q in map(int,p.primes(2500)):
        if q<17 or dcurve%q==0:continue
        if len(p.polrootsmod(p.Polrev(poly),q))!=len(poly)-1:continue
        order=1
        for c in cs:
            E=p.ellinit([0,c[2],0,c[1],c[0]],q)
            if not len(E):break
            order*=int(p.ellcard(E))
        else:
            if gcd(g,order)!=g:
                g=gcd(g,order);proof.append([q,order])
            if g==16:break
    return g,proof

def dump(rows,path):
    path.write_text(json.dumps(rows,separators=(',',':'))+'\n')

def census():
    results=[];counts=Counter()
    for path in sorted((survey_dir/'full-menu').glob('*.gz')):
        source=json.load(gzip.open(path));K=Field(source[0]['job']['field'])
        for r in source:
            j=r['job'];g=r['global_result'];f=j['model']['f'];chars=r['quadratic_character_discriminants'];layers=g['quotient_layers']
            row=dict(seed=j['seed'],field=j['field'],field_seed=j['fieldSeed'],mode=j['fieldMode'],f=f,status='open')
            if g['status']=='complete':
                row.update(status='complete',method='elliptic quotient',affine_points=g['affine_points'],total=g['total'],height=g['abscissa_height_bound'],common_denominator=g['common_denominator'])
            else:
                assert len(layers)>=2 and layers[0]['r']==layers[1]['r'] and Fraction(layers[0]['q'])==-Fraction(layers[1]['q'])
                assert all(l['rank_terms'] and len(l['rank_terms'])==1+len(chars) for l in layers[:2])
                active=[sf(d) for i,d in enumerate([1,*chars]) if any(l['rank_terms'][i][1] for l in layers[:2])]
                row['active_characters']=active
                h=height_result(f,chars)
                if h:row.update(status='height bounded',orbit=h,height=h['x_bound'])
                if len(active)>=2:
                    from quadratic.transfer import apply_target,apply_higher
                    if len(active)==2:apply_target(row,j,active,K,layers,r['bounded']['points'])
                    else:apply_higher(row,j,K,r['bounded']['points'])
                if K.degree==1 or len(active)==1:
                    extra=set()
                    if K.degree>1:
                        cs=tuple(tuple(map(int,l['cubic'])) for l in layers[:2])
                        gtor,proof=reductions(tuple(j['field']),cs,int(p.poldisc(p.Polrev(f)))*f[-1])
                        row['torsion_order_divides']=gtor;row['reductions']=proof
                        if gtor!=16:
                            err=exceptional(Model(K,j['model']),layers)
                            row['exceptional_fibres']=err
                            extra=set(map(tuple,err['affine_points']))
                    tw=1 if K.degree==1 else active[0]
                    evidence=f'{j["seed"]}_{tw}.json'
                    solved=json.loads((root/'rational-lists'/evidence).read_text())
                    row['rational_cover']=evidence
                    special=evidence in TARGETS
                    if special or not solved['unresolved'] or solved.get('exhausted_height'):
                        if special:
                            assert K.degree==1 or gtor==16
                            xx=transfer(evidence,f,tw)
                            row['closure_seed']=TARGETS[evidence]
                        else:
                            xx=list(map(Fraction,solved['finite_x']))
                        model=Model(K,j['model'])
                        pts=points(pt for u in xx for pt in model.direct(K.element(str(u))))
                        assert len(pts)==2*len(xx)-5
                        pts.update(extra)
                        assert set(map(tuple,r['bounded']['points'])).issubset(pts)
                        xx=[K.element(x) if 'v' not in x else p.Mod(p(x),K.pol) for x,y in pts]
                        den=1;hb=1
                        for value in xx:
                            den=lcm(den,*(int(value.lift().polcoef(i).denominator()) for i in range(K.degree)))
                            pol=p.minpoly(value);coeff=list(map(lambda a:Fraction(str(a)),pol.Vec()));n=len(coeff)-1
                            clear=lcm(*(c.denominator for c in coeff))
                            size=max(abs(int(c*clear)) for c in coeff) if n==1 else sum(abs(int(c*clear)) for c in coeff)
                            h,exact=integer_nthroot(size,n);hb=max(hb,int(h)+(not exact))
                        row.update(status='complete',method='rational covers' if K.degree==1 else 'Galois descent and rational covers',
                                   affine_points=sorted(pts),total=1+len(pts),height=hb,common_denominator=den)
                        if special:
                            prefix='Galois descent and ' if K.degree>1 else ''
                            row['method']=prefix+('paired quadratic Chabauty' if TARGETS[evidence]==8 else 'the 11-adic numerator congruence')
            counts[row['status']]+=1;results.append(row)
        print(path.name,counts,flush=True)
    dump(results,root/'census.json')

if __name__=='__main__':census()
