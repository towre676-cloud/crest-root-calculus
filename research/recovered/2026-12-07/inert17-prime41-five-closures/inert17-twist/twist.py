from real_cover import *
import real_cover as rc
from trace_cover import cover_data
from rank_screen import sf
ALL=places();rc.BAD=[p for p in ALL if p.q in (2,3,5,7)];rc.GOOD=[p for p in ALL if p.q not in (2,3,5,7)]
paths,trace=solve(constraints(tuple(range(6)),1,ALL));print('paths',len(paths),'trace',trace,flush=True)
rows=[]
for k,p in enumerate(paths):
    path=p+(0,);win=None;best=100000
    for ix in combinations(range(6),4):
        h=reduce(xor,(path[i] for i in ix),0);n,_=quartic(ix,h);best=min(best,n)
        if n==4:
            g,rec=torsion_order_upper(ix,h)
            if g==4:win=dict(ix=ix,h=h,local_upper=n,torsion_reductions=rec);break
    if win:
        rows.append(dict(path=path,status='rankzero',witness=win));print(k,path,'rankzero',flush=True);continue
    opts=[]
    for ix in combinations(range(6),4):
        h=reduce(xor,(path[i] for i in ix),0);r=cover_data(ix,h)
        if r is None:continue
        ranks,ops=r
        for d0 in (1,2):
            valid=[(op,patt) for e,op,patt in ops if d0==e]
            if not valid:continue
            target=tuple(sf(norm(EL[path[i]^path[ix[-1]]])) for i in ix[:-1]);good=sorted(set(op for op,patt in valid if target==patt));opts.append(dict(ix=ix,h=h,d0=d0,good=good,ranks=ranks))
    common=set.intersection(*[set(x['good']) for x in opts]) if opts else set()
    status='trace_empty' if any(not x['good'] for x in opts) else ('compare' if opts and not common else 'open')
    print(k,path,status,'common',sorted(common),'options',len(opts),'best',best,flush=True)
    rows.append(dict(path=path,status=status,common=sorted(common),opts=opts,best=best))
json.dump(dict(paths=rows,trace=trace,basis=BASIS),open('twist_cover.json','w'),indent=2)
