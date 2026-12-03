"""Regenerate the finite square-class cover, elliptic witnesses, and character descent."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations,product
from functools import reduce
from math import gcd,prod,lcm,isqrt
import gzip,json,sys

def finite_local(b,d,q):
    def val(n):
        k=0
        while n%q==0:n//=q;k+=1
        return k
    def sc(n):
        k=val(n);a=n//q**k
        if q==2:return k%2,(a%8)
        return k%2,(1 if pow(a%q,(q-1)//2,q)==1 else -1)
    def combine(vals):
        unit=prod(u for a,u in vals)
        return sum(a for a,u in vals)%2, unit%8 if q==2 else unit
    extra=3 if q==2 else 1
    depth=max(val(u-v) for u,v in combinations(b,2))+extra
    result=set()
    dsc=sc(d)
    stack=[(0,0)]
    while stack:
        t,n=stack.pop()
        cs=[sc(t-v) if t!=v and val(t-v)<=n-extra else None for v in b]
        if cs.count(None)>1:
            assert n<depth
            stack.extend((t+i*q**n,n+1) for i in range(q))
            continue
        if None in cs:
            assert cs.count(None)==1
            cs[cs.index(None)]=combine([dsc,*[k for k in cs if k is not None]])
        if combine(cs)==dsc:result.add(tuple(cs))
    result.add((dsc,)*5)
    if q==2:
        for n,u in product((1,2),(1,3,5,7)):
            cs=tuple(sc(2**n*(u-v*2**n)) for v in b)
            if combine(cs)==dsc:result.add(cs)
    return result,sc

def run(baseline,seed):
    from seed_closure import certified,TARGETS
    sys.path.insert(0,str(baseline/'field-descent'));sys.path.insert(0,str(baseline/'parallel-perspectivity'))
    from rational import p,normalized,factors,solve
    from survey import Field,Model,points
    rows=json.loads((baseline/'field-descent/census.json').read_text())
    row=next(r for r in rows if r['seed']==seed and r['mode']=='Q')
    f=row['f'];b,d,o,m=normalized(f);L=f[-1];S=sorted({2,*factors(d),*(q for i,j in combinations(b,2) for q in factors(i-j))})
    signs=[tuple(1 if i<j else -1 for i in range(5)) for j in (1,3,5)]
    local={q:finite_local(b,d,q) for q in sorted(set(S)|set(map(int,p.primes(97))))}
    opts=[{tuple(a for a,u in s) for s in local[q][0]} for q in S]
    survivors=[]
    for sg,vs in product(signs,product(*opts)):
        ds=tuple(sg[i]*prod(q**v[i] for q,v in zip(S,vs)) for i in range(5))
        if all(tuple(sc(z) for z in ds) in ls for ls,sc in local.values()):survivors.append(ds)
    record=solve(f)
    known=[s['classes'] for s in record['witnesses']]+record['unresolved']
    assert set(survivors)==set(map(tuple,known)) and len(survivors)==(15 if seed==8 else 9)
    assert json.loads(json.dumps(record))==json.loads((baseline/'field-descent/rational-lists/{}_1.json'.format(seed)).read_text())
    settled=set(record['finite_x'])
    assert len(settled)==8 and len(record['witnesses'])==len(survivors)-6
    xs=certified(seed)
    targets=[]
    for path in sorted((baseline/'parallel-perspectivity/full-menu').glob('*.gz')):
        for r in json.load(gzip.open(path)):
            j=r['job'];rr=next(v for v in rows if v['seed']==j['seed'] and v['field']==j['field'])
            if TARGETS.get(rr.get('rational_cover'))!=seed:continue
            K=Field(j['field']);ff=j['model']['f'];layers=r['global_result']['quotient_layers'][:2];assert len(layers)==2
            cubics=[p.Polrev(list(map(int,l['cubic']))) for l in layers]
            z=p('x');k=Q(layers[0]['k']);q=Q(layers[0]['q']);center=Q(layers[0]['r']);leading=int(layers[0]['L'])
            assert k==q*q and all(Q(l['r'])==center and Q(l['k'])==k and int(l['L'])==leading for l in layers) and Q(layers[1]['q'])==-q
            shifted=p.subst(p.Polrev(ff),z,z+p(str(center)))
            Es=[]
            for l,C in zip(layers,cubics):
                assert leading**2*shifted*(z+p(l['q']))**2/z**4==p.subst(C,z,leading*(z+p(str(k))/z))
                Es.append(p.ellinit([0,C.polcoef(2),0,C.polcoef(1),C.polcoef(0)]))
            from rational import sf
            chars=[1,*K.characters];hi=[[int(p.ellrank(E if c==1 else p.elltwist(E,c))[1]) for c in chars] for E in Es]
            active=[sf(c) for i,c in enumerate(chars) if any(t[i] for t in hi)]
            assert len(active)==1;tw=active[0];ratio=Q(tw*ff[-1],L)
            assert ratio>0 and isqrt(ratio.numerator)**2==ratio.numerator and isqrt(ratio.denominator)**2==ratio.denominator and all(tw*v==ratio*a for v,a in zip(ff,f))
            if K.degree>1:
                orders=[]
                for prime,order in rr['reductions']:
                    assert len(p.polrootsmod(p.Polrev(j['field']),prime))==K.degree and prime>=3
                    assert int(p.poldisc(p.Polrev(ff)))*ff[-1]%prime
                    assert prod(int(p.ellcard(E,prime)) for E in Es)==order;orders.append(order)
                assert reduce(gcd,orders)==16
            model=Model(K,j['model']);pairs=points(pt for xx in xs for pt in model.direct(K.element(str(xx))))
            assert len(pairs)==(23 if seed==8 else 11)
            assert rr['status']=='complete' and set(map(tuple,rr['affine_points']))==pairs
            assert rr['height']==max(max(abs(a.numerator),a.denominator) for a in xs)
            assert rr['common_denominator']==lcm(*(a.denominator for a in xs))
            rec=dict(seed=j['seed'],field=j['field'],field_seed=j['fieldSeed'],mode=j['fieldMode'],f=ff,active=active,rank_upper=hi,twist_ratio=str(ratio),
                     total=1+len(pairs),affine_points=sorted(pairs),height=max(max(abs(a.numerator),a.denominator) for a in xs),common_denominator=lcm(*(a.denominator for a in xs)))
            targets.append(rec)
    assert len(targets)==(8 if seed==8 else 5)
    return dict(prime_support=S,squareclasses=sorted(survivors),settled_classes=len(record['witnesses']),rows=targets)

if __name__=='__main__':
    root=Path(__file__).resolve().parent.parent
    print(json.dumps({seed:run(root,seed) for seed in (8,103)},indent=2))
