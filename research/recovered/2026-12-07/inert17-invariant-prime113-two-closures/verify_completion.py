"""Complete the two remaining rank-certified targets and verify both source point lists."""
from prior_complete_points import *
from screen2 import data
from quadratic_mw import candidate_coords,abs11
from math import isqrt
from basis_witnesses import mod
from collections import Counter

def reconstruct(a,M):
    B=isqrt((M-1)//2)
    ans={Q(n,k) for k in range(1,B+1) if abs(n:=(a*k+M//2)%M-M//2)<=B and gcd(n,k)==1}
    assert len(ans)==1,(a,M,ans)
    return ans.pop()

def path_at(C,v,path):
    F=C.F;vs=[ka(ks(a,v),(Q(b),Q(0))) for a,b in C.forms]
    assert all(x!=(0,0) for x in vs)
    for i in range(6):
        q=F.mul(F.mul(vs[i],qi(vs[-1],F)),qi(C.EL[path[i]],F))
        if sqrtK(q,F) is None:return False
    return True

def generate_new(key):
    s,d,c=key;stem='_'.join(map(str,key));H,L,P,path,rhs=data(key,0);C=H.C;F=C.F;p=L.p
    cover=json.load(open('cover_'+stem+'.json'));counts=Counter(row['status'] for row in cover['rows']);assert counts=={'rankzero':6,'trace_empty':3,'open':3}
    # Verify the rotation permutes all three open paths; check the signs exactly.
    perm=[next((i,sg) for i,f in enumerate(C.forms) for sg in (1,-1) if (-b,a+b)==tuple(sg*v for v in f)) for a,b in C.forms]
    assert perm==[(5,1),(3,-1),(1,1),(2,1),(0,-1),(4,1)]
    assert C.EL[1]==(Q(-1),Q(0));assert all(C.F.rational_rep(C.EL[h]) is not None for h in path)
    openpaths=[r['path'] for r in cover['rows'] if r['status']=='open'];paths=[];z=path
    for _ in range(3):
        paths.append(z);t=[z[i]^(1 if sg==-1 else 0) for i,sg in perm];z=[v^t[-1] for v in t]
    assert z==path and set(map(tuple,paths))==set(map(tuple,openpaths))
    # All bad primes finished.  The finite content RHS must be fully distinct at p^2 on each retained disc.
    contents=json.load(open('full_content_'+stem+'_0.json'))['contents'];assert [(j['q'],j['which']) for j in contents]==[(j.q,j.which) for j in H.places]
    assert all(j['patterns'] for j in contents)
    branch=json.load(open('branch_refine_'+stem+'_0.json'));assert len(branch)==6 and all(not j['ordinates'] for j in branch)
    inv=json.load(open('invariant_'+stem+'_0.json'));assert len(inv)==6 and all(j['det'] for row in inv for j in row['roots'])
    assert all('unresolved' not in j['result'] and 'singular' not in j['result'] for row in inv for j in row['roots'])
    initial=json.load(open('screen2_'+stem+'_0.json'))
    # Exact coverage cross-check: every square-root branch of every invariant root
    # matches the initial ordinary rational residue chart.
    expected=set();excluded=set()
    for row in inv:
        for j in row['roots']:
            if j['result']=='nonsquare mod p':continue
            for y in range(p):
                if y*y%p==j['B']:
                    disc=(row['chart'],(row['r']+p*j['X'],p*y));expected.add(disc)
                    if j['result']=='odd valuation B; excluded':excluded.add(disc)
    actual={(ch,tuple(z)) for ch,z in initial['nonbranch'] if z[1]%p==0}
    assert expected==actual
    height=json.load(open('refine_'+stem+'_0.json'));assert all(j['det'] and j['rhs']==1 for j in height['discs'])
    assert excluded==actual-{(j['ch'],tuple(j['z'])) for j in height['discs'] if j['z'][1]%p==0}

    mw=json.load(open('quadratic_mw_'+stem+'_0.json'));assert {(j['ch'],tuple(j['z'])) for j in mw['initial']}=={(j['ch'],tuple(j['z'])) for j in height['discs']}
    first=mw['receipts'][0];assert first['q']==113 and first['after']==2
    # Check the complete survivor comparison explicitly from the finite tuple table.
    good=set(map(tuple,first['tuples']));g,h=first['coeff'];surv=[]
    for row in mw['initial']:
        cc=candidate_coords(L,row['ch'],row['z']);assert cc==tuple(map(tuple,row['coords']))
        if tuple(abs11(a*g+b*h) for a,b in cc) in good:surv.append(row)
    assert len(surv)==2 and set((j['ch'],tuple(j['z'])) for j in surv)==set((j['ch'],tuple(j['z'])) for j in mw['left'])
    witnesses=[];M=p**5
    for row in surv:
        assert row['ch']==0
        r=[z for ch,z in height['stages']['5'] if ch==0 and [v%p**2 for v in z]==row['z']];assert len(r)==1
        v=tuple(reconstruct(t,M) for t in r[0]);assert v[1] and [mod(t,M) for t in v]==r[0]
        w2=reduce(F.mul,((a*v[0]+b,a*v[1]) for a,b in C.forms),(Q(c),Q(0)));w=sqrtK(w2,F);assert w is not None and F.mul(w,w)==w2
        assert path_at(C,v,path)
        witnesses.append((v,w));print(key,'exact representative',v,'ordinate',w,flush=True)
    assert witnesses[0][0]==(witnesses[1][0][0],-witnesses[1][0][1])
    # Rotate both abscissae and verify the exact path and curve membership in every target.
    vs=set();one=(Q(1),Q(0));vlist=[v for v,w in witnesses]
    for pp in paths:
        for v in vlist:
            assert path_at(C,v,pp);vs.add(v)
            assert sqrtK(reduce(F.mul,((a*v[0]+b,a*v[1]) for a,b in C.forms),(Q(c),Q(0))),F) is not None
        vlist=[qi(sub(one,v),F) for v in vlist]
    assert len(vs)==6
    rat=json.load(open('height_'+stem+'_rational.json'));assert all(r['witness'] or r.get('height',{}).get('closed') for row in rat['rational'] for r in row['cover'])
    rational=[tuple(q) for row in rat['rational'] for r in row['cover'] if not r['witness'] for q in r['height']['known']];assert len(set(rational))==3
    f=quintic(s);assert f==BASE[s]
    xs={(1/(Q(-b,a)-s),Q(0)) for a,b in C.forms if Q(-b,a)!=s}
    xs|={(Q(0),Q(0)) if B==0 else (1/(Q(A,B)-s),Q(0)) for A,B in rational};assert len(xs)==8
    xs|={qi(sub(v,(Q(s),Q(0))),F) for v in vs};assert len(xs)==14
    pts=set()
    for x in xs:
        y=sqrtK(evalk([c*u for u in f],x,F),F);assert y is not None and F.mul(y,y)==evalk([c*u for u in f],x,F);pts|={(x,y),(x,ks(-1,y))}
    assert len(pts)==23 and sum(x[1]!=0 for x,y in pts)==12
    # Recheck the quotient polynomial identity for the normalized curve.
    from rational_polynomial import add as pa,scl as ps
    vF=[1]
    for a,b in C.forms:vF=pmul(vF,[b,a])
    D=L.D;X=[0,D,-D];P=[1]
    for e in L.E:P=pmul(P,pa(X,[-e]))
    assert P==ps(D*D*c,vF)
    # Original census: seed33 is scale 1; seed60 is scale -1, K=Q(sqrt13).
    seed,tw=(33,1) if s==3 else (60,-1);scale=(Q(1),Q(0)) if s==3 else (Q(0),Q(1,13));assert F.mul(scale,scale)==(Q(tw,c),Q(0))
    ff=[tw*u for u in f];pts={(x,F.mul(scale,y)) for x,y in pts};assert len(pts)==23
    for x,y in pts:assert F.mul(y,y)==evalk(ff,x,F)
    den=lcm(*(z.denominator for x,y in pts for z in x));print('CLOSED',seed,key,'24 projective points; common denominator',den,flush=True)
    return dict(seed=seed,field_polynomial_ascending=[-13,0,1],source_target=key,source_active_characters=[1,13],source_status='open',coefficients_ascending=ff,points_at_infinity=1,total_projective=24,common_x_denominator_in_power_basis=den,affine_points=[dict(x=list(map(str,x)),y=list(map(str,y))) for x,y in sorted(pts)],normalized_abscissa_orbit=[list(map(str,v)) for v in sorted(vs)],representative_witnesses=[dict(v=list(map(str,v)),w=list(map(str,w))) for v,w in witnesses])
if __name__=='__main__':
    rows=[generate_new(k) for k in [(3,13,1),(5,13,-13)]]
    json.dump(dict(source=SOURCE,source_completed=991,prior_additions=16,additional_rows=2,certified_total=1009,open_remaining=239,rows=rows),open('two_completed_rows.json','w'),indent=2)
    print('ALL CLOSURE ASSERTIONS PASSED; 1009/1248 including prior passes',flush=True)
