"""Recompute two-character transfers and re-evaluate each point on its original curve."""
from pathlib import Path
from functools import lru_cache
from math import prod,gcd,lcm
from fractions import Fraction as Q
import sys,json,gzip
ROOT=Path(__file__).resolve().parent
FD=ROOT.parent
MENU=FD.parent/'parallel-perspectivity'
sys.path[:0]=[str(FD),str(MENU)]
from survey import Field,Model,points
from rational import p,sf
from orbit_height import orbit_input
from census import reductions

def target_key(f,active):
    a,b=active
    return orbit_input(tuple(f)),sf(a*b),min(sf(a*f[0]),sf(b*f[0]))

@lru_cache(None)
def load_targets():
    with gzip.open(ROOT/'targets.json.gz') as fh:
        records=json.load(fh)
    assert len(records)==297
    return {tuple(t['key']):t for t in records}

@lru_cache(None)
def higher():
    with gzip.open(ROOT/'higher.json.gz') as fh:
        records=json.load(fh)
    assert len(records)==114
    return {(t['s'],tuple(t['field']),t['c']):t for t in records}

def apply_higher(row,j,K,bounded):
    f=j['model']['f']
    s=orbit_input(tuple(f))
    c=min(sf(f[0]*a) for a in [1,*K.characters])
    target=higher()[s,tuple(j['field']),c]
    row['full_field_target']=[s,c]
    if not target['complete']:return
    assert K.degree==4 and sf(c*f[0]) in [1,*map(sf,K.characters)]
    model=Model(K,j['model'])
    roots=list(map(lambda a:Q(str(a)),p.nfroots(None,p.Polrev(f))))
    assert len(roots)==5
    candidates=set(roots+[Q(0)]+list(map(Q,target['extra'])))
    pts=points(pt for u in candidates for pt in model.direct(K.element(str(u))))
    assert set(map(tuple,bounded)).issubset(pts)
    xx=set()
    for a,b in pts:
        xx.add(Q(a))
        assert p.Mod(p(b),K.pol)**2==p.subst(p.Polrev(f),p('x'),K.element(a))
    row.update(status='complete',method='direct biquadratic square classes',
               affine_points=sorted(pts),total=len(pts)+1,height=max(max(abs(t.numerator),t.denominator) for t in xx),
               common_denominator=lcm(*(t.denominator for t in xx)))

def apply_target(row,j,active,K,layers,bounded,check=False):
    f=j['model']['f']
    key=target_key(f,active)
    s,d,c=key
    assert sf(c*f[0]) in active
    target=load_targets()[key]
    row['quadratic_target']=list(key)
    if check or K.degree==4:
        E=[]
        X=p('x')
        for layer in layers[:2]:
            a=p(layer['q'])
            L=int(layer['L'])
            assert a*a==p(layer['k']) and a and L==f[-1]
            poly=p.Polrev(list(map(int,layer['cubic'])))
            assert L**2*p.subst(p.Polrev(f),X,X+p(layer['r']))*(X+a)**2/X**4==p.subst(poly,X,L*(X+a*a/X))
            E.append(p.ellinit([0,poly.polcoef(2),0,poly.polcoef(1),poly.polcoef(0)]))
        assert layers[0]['r']==layers[1]['r'] and p(layers[0]['q'])==-p(layers[1]['q'])
        assert [sf(t) for t in [1,*K.characters] if any(p.ellrank(e if t==1 else p.elltwist(e,t))[1] for e in E)]==active
    if K.degree==4:
        cs=tuple(tuple(map(int,layer['cubic'])) for layer in layers[:2])
        disc=int(p.poldisc(p.Polrev(f)))*f[-1]
        g,proof=reductions(tuple(j['field']),cs,disc)
        assert g==16 and gcd(*(n for q,n in proof))==16
        for q,n in proof:
            assert p.isprime(q) and q>2 and disc%q and len(p.polrootsmod(K.pol,q))==4
            assert all(e.disc()%q for e in E) and prod(int(p.ellcard(e,q)) for e in E)==n
        row.update(torsion_order_divides=g,reductions=proof)
    if key in {(12,-3,-1),(7,-7,-7)}:
        # Separate proof stage. Run proof17.py to recompute the global exclusions.
        from quadratic.proof17 import pointlist,transfer18
        assert (j['seed'],tuple(j['field'])) in {
            (7,(3,0,1)),(169,(3,0,1)),(18,(7,0,1)),(18,(144,0,4,0,1))}
        if K.degree==4:transfer18()
        result=pointlist(j['seed'])
        assert f==result['f']
        pts=points(pt for u in {a for a,b in result['affine_points']} for pt in Model(K,j['model']).direct(K.element(u)))
        assert pts==set(result['affine_points']) and set(map(tuple,bounded)).issubset(pts)
        row.update(result,status='complete',method='two-character 17-adic numerator descent')
        return
    if not target['complete']:return
    assert not target['missing_twists'] and not target['unresolved']
    xx=list(map(Q,target['finite_x']))
    model=Model(K,j['model'])
    pts=points(pt for u in xx for pt in model.direct(K.element(str(u))))
    assert len(pts)==2*len(xx)-5 and set(map(tuple,bounded)).issubset(pts)
    assert len(xx)==len(set(xx))
    for a,b in pts:
        x0=K.element(a)
        y0=p.Mod(p(b),K.pol)
        assert y0**2==p.subst(p.Polrev(f),p('x'),x0)
    row.update(status='complete',method='quadratic square classes and elliptic descent' if K.degree==2 else 'character descent to a quadratic field',
               affine_points=sorted(pts),total=len(pts)+1,height=max(max(abs(t.numerator),t.denominator) for t in xx),
               common_denominator=lcm(*(t.denominator for t in xx)))

if __name__=='__main__':
    from collections import Counter
    if not __debug__:raise RuntimeError('Assertions required')
    if (FD/'census.json').exists():rows=json.load(open(FD/'census.json'))
    else:rows=json.load(gzip.open(FD/'census.json.gz'))
    table={(r['seed'],tuple(r['field'])):r for r in rows}
    counts=Counter()
    for path in sorted((MENU/'full-menu').glob('*.gz')):
        records=json.load(gzip.open(path))
        K=Field(records[0]['job']['field'])
        for r in records:
            j=r['job']
            row=table[j['seed'],tuple(j['field'])]
            active=row.get('active_characters',[])
            if len(active)<2:continue
            assert row['f']==j['model']['f'] and K.characters==r['quadratic_character_discriminants']
            before=row.copy()
            if len(active)>2:apply_higher(row,j,K,r["bounded"]["points"])
            else:apply_target(row,j,active,K,r['global_result']['quotient_layers'],r['bounded']['points'],True)
            if '--update' not in sys.argv:assert before==row
            counts[row['mode'],row['status']]+=1
        print(path.name,counts,flush=True)
    assert sum(counts.values())==670
    if '--update' in sys.argv:
        (FD/'census.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')

