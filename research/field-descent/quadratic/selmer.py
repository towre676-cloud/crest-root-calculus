"""Test quartic covers with a twist defined only over the quadratic field."""
from finish import *
from independent import equations,insert
from collections import Counter

def local_four(place,linear,h,basis):
    q=place.q
    K=place.K
    mat=transpose([place.code(g) for g in basis],place.width)
    const=place.code(h)
    omega=p.nfbasistoalg(K,p.Col([0,1]))
    digits=[p(i)+j*omega for i in range(q) for j in range(q if place.f==2 else 1)]
    stack=[(True,p(0),1),(False,p(0),0)]
    patterns=set()
    limit=4*(2**(place.e*place.f) if q==2 else 1)
    while stack and len(patterns)<limit:
        rev,z,n=stack.pop()
        A,B=(p(1),z) if rev else (z,p(1))
        values=[a*A+b*B for a,b in linear]
        unknown=[i for i,w in enumerate(values) if not w or place.val(w)+place.precision>n]
        if len(unknown)>1:
            assert n<32
            t=place.uniform**n
            # At large odd residue fields first try the classes adjacent to branch roots.
            stack.extend((rev,z+t*g,n+1) for g in digits)
            continue
        cs=[place.code(w) if i not in unknown else 0 for i,w in enumerate(values)]
        rem=reduce(xor,cs,const)
        if unknown:cs[unknown[0]]=rem
        elif rem:continue
        # A single undetermined class may be only a necessary value if the disk
        # has a fixed positive distance from its root. Only genuine samples count.
        if unknown:
            k=unknown[0]
            if values[k] and place.val(values[k])<n:
                if q!=2:raise ArithmeticError()
                t=place.uniform**n
                stack.extend((rev,z+t*g,n+1) for g in digits)
                continue
        patterns.add((cs[1]^cs[0])|((cs[2]^cs[0])<<place.width))
    assert len(patterns)==limit
    return mat,sorted(patterns)

def four_bound(s,d,c,ix,basis,h):
    K=field(d)
    linear=[forms(s)[i] for i in ix]
    n=len(basis)
    eq={}
    for q in rational_support(s,c,d):
        for P in p.idealprimedec(K,q):
            mat,pattern=local_four(Place(K,P),linear,h,basis)
            rows=list(mat)+[m<<n for m in mat]
            for mask,rhs in equations(pattern,len(rows)):
                insert(eq,reduce(xor,(rows[i] for i in bits(mask)),0),rhs)
    if d>0:
        roots=sorted(Q(-b,a) for a,b in linear)
        examples=[roots[0]-1]+[(a+b)/2 for a,b in zip(roots,roots[1:])]
        for j in [0,1]:
            row=sum(signs(g,d)[j]<<i for i,g in enumerate(basis))
            allowed=[]
            for t in examples:
                cs=[int(a*t+b<0) for a,b in linear]
                if sum(cs)%2==signs(h,d)[j]:
                    allowed.append((cs[1]^cs[0])+2*(cs[2]^cs[0]))
            for mask,rhs in equations(allowed,2):
                insert(eq,((mask&1)*row)^((mask>>1)*(row<<n)),rhs)
    assert 2*n-len(eq)>=2
    return 2*n-len(eq)

def selmer_finish(data):
    s,d,c=data['key']
    basis=[p.Mod(p(z),v*v-d) for z in data['basis']]
    @lru_cache(None)
    def test(ix,k):
        h=prod((basis[i] for i in bits(k)),start=p.Mod(1,v*v-d))
        if rational(h,d) is not None:return None
        bound=four_bound(s,d,c,ix,basis,h)
        if bound!=2:return None
        a,b=forms(s)[ix[0]]
        terms=[(u,a*t-b*u) for u,t in (forms(s)[i] for i in ix[1:])]
        L=a*h*prod(t for u,t in terms)
        r,t,z=[-L*u/w for u,w in terms]
        K=field(d)
        E=p.ellinit([0,-r-t-z,0,r*t+r*z+t*z,-r*t*z],K)
        if int(p.elltors(E)[0])!=4:return None
        return str(p.lift(h))
    left=[]
    for index in data['unresolved']:
        rec=data['records'][index]
        path=rec['path']+[0]
        for ix in combinations(range(6),4):
            k=reduce(xor,[path[i] for i in ix])
            result=test(ix,k)
            if result:
                rec['selmer']=[ix,result]
                break
        else:left.append(index)
    data['unresolved']=left
    data['complete']=not left and not data['missing_twists']
    return data
