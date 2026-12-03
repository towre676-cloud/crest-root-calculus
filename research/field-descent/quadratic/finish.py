"""Pull back torsion, and intersect conjugation constraints on partial-rank covers."""
from scan import *
from math import gcd
x=p('x')

def quintic(s,c):
    return tuple(map(int,prod(a+(b+a*s)*x for a,b in forms(s)).Vecrev())) if c==1 else tuple(c*v for v in quintic(s,1))

@lru_cache(None)
def torsion(s,d,ix,r):
    E,roots,L=elliptic(s,ix,r)
    EK=p.ellinit(E[:5],field(d))
    order,ns,gs=p.elltors(EK)
    assert int(order)==prod(map(int,ns))
    a,b=forms(s)[ix[0]]
    found=set()
    if int(order)>4:
        for ms in product(*(range(int(n)) for n in ns)):
            P=p([0])
            for i,m in enumerate(ms):
                P=p.elladd(EK,P,p.ellmul(EK,gs[i],m))
            if len(P)==1 or P[0] in roots:continue
            z=P[0]
            if L-(b+a*s)*z:found.add(str(p.lift(a*z/(L-(b+a*s)*z))))
    return int(order),sorted(found)

def matmul(A,B):
    a,b,c,d=A
    h,k,l,m=B
    return (a*h+b*l,a*k+b*m,c*h+d*l,c*k+d*m)
def normalize(A):
    g=gcd(*A)
    if next(a for a in A if a)<0:g=-g
    return tuple(v//g for v in A)

@lru_cache(None)
def involutions(s,d,ix,r,flag):
    E,roots,L=elliptic(s,ix,r)
    R=E if flag==1 else p.elltwist(E,d if d%4==1 else 4*d)
    total,ns,gs=p.elltors(R)
    if int(total)!=4:return ()
    a,b=forms(s)[ix[0]]
    # Input x maps to the monic cubic via L*x/(a+(b+as)x).
    M=(L,0,b+a*s,a)
    inv=(a,0,-b-a*s,L)
    out=[]
    for t in roots:
        delta=prod(t-r0 for r0 in roots if r0!=t)
        T=(t,delta-t*t,1,-t)
        out.append(normalize(matmul(inv,matmul(T,M))))
    return tuple(out)
def nonrational(s,d,options,norms):
    # The trace line has rational coefficients. Its value at each 2-torsion
    # abscissa determines the square class of the trace by the chord law.
    sets=[]
    for ix,r,flag in options:
        ops=involutions(s,d,tuple(ix),r,flag)
        if not ops:continue
        _,roots,_=elliptic(s,tuple(ix),r)
        twist=1 if flag==1 else d
        target=[kernel(norms[ix[0]]*norms[k]) for k in ix[1:]]
        good=[]
        for j,t in enumerate(roots):
            signed=[kernel(twist*(t-u)) if u!=t else kernel(prod(t-h for h in roots if h!=t)) for u in roots]
            if signed==target:good.append(ops[j])
        if not good:return []
        sets.append(good)
    if not sets or set.intersection(*map(set,sets)):return None
    out=set()
    for M in sets[0]:
        others=next(o for o in sets[1:] if M not in o)
        a,b,c,h=M
        for u,t,w,k in others:
            pol=(a*x+b)*(w*x+k)-(u*x+t)*(c*x+h)
            assert pol
            for root in p.nfroots(field(d),pol):
                y=p.lift(root)
                if not y.polcoef(1):continue
                if p.subst(y,v,-v)*(c*y+h) % (v*v-d) == (a*y+b) % (v*v-d):
                    out.add(str(y))
    return sorted(out)

@lru_cache(None)
def known_rational():
    from orbit_height import orbit_input
    import rational
    folder=Path(rational.__file__).parent
    rows=json.load(open(folder/'census.json'))
    base={r['seed']:r['f'] for r in rows if r['mode']=='Q'}
    xs={}
    for row in rows:
        if row['mode']=='Q' and row['status']=='complete':
            f=row['f']
            xs[orbit_input(tuple(f)),kernel(f[0])]=sorted({a for a,b in row['affine_points']})
    for path in (folder/'rational-lists').glob('*.json'):
        record=json.load(open(path))
        if not record['unresolved'] or record.get('exhausted_height'):
            f=base[int(path.stem.split('_')[0])]
            xs[orbit_input(tuple(f)),kernel(f[0]*record['twist'])]=record['finite_x']
    return xs

@lru_cache(None)
def rational_x(s,c):
    if (s,c) in known_rational():return known_rational()[s,c]
    from rational import solve
    f=quintic(s,c)
    data=solve(f)
    if data['unresolved']:
        from orbit_height import orbit_ranks
        if orbit_ranks(f,1)>1:return None
        from exhaust_height import exhaustive
        extra,stats=exhaustive(f,1,data['unresolved'])
        return sorted(set(data['finite_x'])|set(map(str,extra)))
    return data['finite_x']

def filter_x(s,d,c,candidates):
    f=p.Polrev(quintic(s,c))
    K=field(d)
    out=[]
    for value in sorted(set(candidates)):
        a=p.Mod(p(value),v*v-d)
        b=p.subst(f,x,a)
        if not b or len(p.nfroots(K,x*x-b)):out.append(value)
    return out

def finish(data):
    s,d,c=data['key']
    xs={str(Q(-a,b+a*s)) for a,b in forms(s) if b+a*s}
    xs.add('0')
    unresolved=[]
    need_rational=False
    norms=[kernel(p.norm(p.Mod(p(el),v*v-d))) for el in data['basis']]
    for j,rec in enumerate(data['records']):
        options=rec['options']
        both=next((op for op in options if op[2]==3),None)
        if both:
            ix,r,_=both
            order,extra=torsion(s,d,tuple(ix),r)
            xs.update(extra)
            rec['torsion_order']=order
            continue
        classes=[kernel(prod(norms[i] for i in bits(z))) for z in rec['path']]+[1]
        vals=nonrational(s,d,options,classes)
        if vals is None:
            unresolved.append(j)
        else:
            if all(u==1 for u in classes):need_rational=True
            rec['intersection']=vals
            xs.update(vals)
    missing=[]
    if need_rational:
        for t in (c,kernel(c*d)):
            vals=rational_x(s,t)
            if vals is None:missing.append(t)
            else:xs.update(vals)
    data.update(finite_x=filter_x(s,d,c,xs),missing_twists=missing,unresolved=unresolved,
                complete=not missing and not unresolved)
    return data
