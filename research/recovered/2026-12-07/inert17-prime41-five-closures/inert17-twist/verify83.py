"""Short terminal certificate: the pair of unresolved discs cannot contain a rational t."""
from mw_sieve import *
from pathlib import Path

def check():
    assert __debug__
    for i in (1,2):
        E,k,x,y,recip=MODELS[i]
        assert bounds(E)['rank_upper']==1
        assert y*y==fx(E,x)
        assert tuple(sf(x-e) for e in E) not in torsion(E)
        print('rank and torsion', E,bounds(E)['selmer'],torsion_certificate(E))
    # independently verify that the open residue classes force (1,0), in absolute sign classes
    iso=json.load(open('final_isolation_3_2_1.json'))
    open_discs=sorted(r['t_mod_p2'] for r in iso if not r['known'])
    assert open_discs==[16,105]
    for t in [*open_discs,60,61]:
        a,d=formal_constraints(t);print('11^2',t,a[1:3]);assert a[1:3]==([1,0] if t in open_discs else [1,1])
    q=83;sq=roots_mod(q);maps=[]
    for i in (1,2):
        E,k,x,y,r=MODELS[i];assert card(E,q)==88
        assert len({z%q for z in E})==3
        G=mul((x%q,y%q),8,E,q);assert G is not None and mul(G,11,E,q) is None
        logs={mul(G,n,E,q):n for n in range(11)};assert len(logs)==11
        maps.append((E,k,logs))
        print('83 quotient',E,'8P',G,'order',11)
    rows=[]
    for t in [*range(q),None]:
        if any(u%q not in sq for u in square_forms(t,q)):continue
        labels=[]
        for E,k,log in maps:
            x=quotient_x(t,q,k,False);R=None if x is None else (x,sq[fx(E,x)%q]);W=mul(R,8,E,q)
            labels.append(signclass(log[W]) if W in log else None)
        rows.append([t,*labels]);print(t,*labels)
    assert rows==[[10,1,5],[21,4,0],[22,5,3],[33,2,4],[41,1,1],[42,1,1],[50,2,4],[61,5,3],[62,4,0],[73,1,5]]
    assert all(row[1:]!=[1,0] for row in rows)
    print('OPEN REFLECTION DISCS EXCLUDED')
    json.dump({'prime':q,'open_discs':open_discs,'open_coordinates':[1,0],'known_coordinates':[1,1],'admissible_reductions':rows},open('prime83_certificate.json','w'),indent=2)
if __name__=='__main__':check()
