"""Compute necessary projective square-class tuples in a quadratic field."""
from functools import lru_cache,reduce
from operator import xor
from itertools import product,combinations
from math import prod,isqrt
from fractions import Fraction as Q
from cypari2 import Pari
from classes import forms,primes

p=Pari()
p.allocatemem(64000000,600000000,silent=True)
v=p('v')
@lru_cache(None)
def field(d):
    K=p.bnfinit(v*v-d,1)
    assert p.bnfcertify(K)==1
    return K

def rational_support(s,c,d):
    a=2*c*prod(i*l-j*k for (i,j),(k,l) in combinations(forms(s),2))
    S={int(q) for q in p.factorint(abs(a))[0]}
    # In the nonprincipal cases ensure every ideal class has a representative supported in S.
    if int(field(d).bnf_get_no())!=1:
        S.update(primes(isqrt(abs(int(p.nfdisc(v*v-d))))+1))
    return sorted(S)

def signs(x,d):
    t=p.lift(x)
    a,b=t.polcoef(0),t.polcoef(1)
    assert a or b
    if a*a>b*b*d:return (1,1) if a<0 else (0,0)
    return (0,1) if b<0 else (1,0)

def transpose(values,n):
    return tuple(sum(((int(a)>>j)&1)<<i for i,a in enumerate(values)) for j in range(n))

class Place:
    def __init__(self,K,P):
        self.K=K
        self.P=P
        self.q=int(P[0])
        self.e=int(P[2])
        self.f=int(P[3])
        self.uniform=p.nfbasistoalg(K,P[1])
        assert self.val(self.uniform)==1
        self.width=2+(self.e*self.f if self.q==2 else 0)
        self.precision=1+(2*self.e if self.q==2 else 0)
        self.units=[p(1)]
        if self.q==2:
            self.bid=p.idealstar(K,p.idealpow(K,P,self.precision),2)
            assert len(self.bid.bid_get_cyc())==self.width-1 and all(int(t)%2==0 for t in self.bid.bid_get_cyc())

    def val(self,a):
        return int(p.idealval(self.K,a,self.P))

    def code(self,a):
        k=self.val(a)
        u=a/self.uniform**k if k else a
        if self.q==2:
            return k%2+sum((int(b)%2)<<(i+1) for i,b in enumerate(p.ideallog(self.K,u,self.bid)))
        for j,g in enumerate(self.units):
            if p.nfislocalpower(self.K,self.P,g*u,2):
                return (k%2)+2*j
        j=len(self.units)
        self.units.extend([g*u for g in self.units])
        assert len(self.units)<=2**(self.width-1)
        return (k%2)+2*j

    def residue_basis(self):
        if self.f==1:return p(0)
        assert self.f==2
        degree=len(self.K.nf_get_zk())
        for j in range(1,degree):
            root=p.nfbasistoalg(self.K,p.Col([int(i==j) for i in range(degree)]))
            t=p.nfmodpr(self.K,root,self.P)
            if t**self.q!=t:return root
        raise ValueError('Missing residue generator')

    def constraint(self,s,c,basis):
        linear=forms(s)
        mat=transpose([self.code(a) for a in basis],self.width)
        if not any(mat):
            return None
        if self.q**self.f>149:
            parities=set()
            for i,(a,b) in enumerate(linear):
                v=[self.val(p(a*t-b*u)) if i!=j else 0 for j,(u,t) in enumerate(linear)]
                for n in range(max(v)+3):
                    orders=[n if i==j else min(n,w) for j,w in enumerate(v)]
                    if (sum(orders)+self.val(p(c)))%2==0:
                        parities.add(transpose([r^orders[-1] for r in orders[:-1]],1))
            return mat[:1],sorted(parities)
        root=self.residue_basis()
        digits=[p(i)+j*root for i in range(self.q) for j in range(self.q if self.f==2 else 1)]
        const=self.code(p(c))
        stack=[(False,p(0),0),(True,p(0),1)]
        result=set()
        while stack:
            rev,z,n=stack.pop()
            A,B=(p(1),z) if rev else (z,p(1))
            values=[a*A+b*B for a,b in linear]
            unknown=[i for i,t in enumerate(values) if not t or self.val(t)+self.precision>n]
            if len(unknown)>1:
                assert n<40
                u=self.uniform**n
                stack.extend((rev,z+x*u,n+1) for x in digits)
                continue
            cs=[self.code(t) if i not in unknown else 0 for i,t in enumerate(values)]
            last=reduce(xor,cs,const)
            if unknown:cs[unknown[0]]=last
            elif last:continue
            result.add(transpose([t^cs[5] for t in cs[:5]],self.width))
        return mat,sorted(result)

def real_constraint(s,c,basis,d):
    mat=transpose([a+2*b for a,b in map(lambda x:signs(x,d),basis)],2)
    roots=sorted(Q(-b,a) for a,b in forms(s))
    samples=[roots[0]-1,roots[-1]+1]+[(a+b)/2 for a,b in zip(roots,roots[1:])]
    patterns=set()
    for x in samples:
        vals=[int(a*x+b<0) for a,b in forms(s)]
        if sum(vals)%2==int(c<0):
            patterns.add(sum((vals[i]^vals[-1])<<i for i in range(5)))
    return mat,list(product(sorted(patterns),repeat=2))

def bits(k):
    while k:
        u=k&-k
        yield u.bit_length()-1
        k-=u

def elimination(mat,basis):
    # Each independent local bit stores a linear form in the global basis.
    # Dependencies are equations on five right-hand sides in parallel.
    new=basis.copy()
    relations=[]
    pivots=[]
    for j,row in enumerate(mat):
        expr=1<<(len(basis)+j)
        while row:
            k=row.bit_length()-1
            if k not in new:
                new[k]=(row,expr)
                pivots.append(j)
                break
            r,x=new[k]
            row^=r
            expr^=x
        if not row:relations.append(expr)
    return relations,pivots

def project(data,rows):
    return tuple(reduce(xor,(data[j] for j in line),0) for line in rows)

def intersect(constraints,n):
    states=[()]
    base={}
    trace=[]
    while constraints:
        options=[]
        size=len(base)
        for idx,(name,mat,allowed) in enumerate(constraints):
            rel,piv=elimination(mat,base)
            first=[list(bits(v&((1<<size)-1))) for v in rel]
            second=[list(bits(v>>size)) for v in rel]
            buckets={}
            for row in allowed:
                buckets.setdefault(project(row,second),[]).append(tuple(row[i] for i in piv))
            if not rel:cost=len(states)*len(allowed)
            else:cost=sum(len(buckets.get(project(state,first),())) for state in states[:200])*len(states)/min(len(states),200)
            options.append((cost**(1/max(1,len(piv))) if cost>=len(states) else cost/len(states),idx,first,buckets,piv))
        # Prefer restrictive dependent places, then low branching per new bit.
        def score(o):
            _,idx,first,buckets,piv=o
            if not first:return len(constraints[idx][2])**(1/max(1,len(piv)))
            r=sum(len(buckets.get(project(state,first),())) for state in states[:200])/min(len(states),200)
            return r**(1/max(1,len(piv))) if r!=1 or piv else 1.01
        _,idx,first,buckets,piv=min(options,key=score)
        name,mat,allowed=constraints.pop(idx)
        states=[state+extra for state in states for extra in buckets.get(project(state,first),())]
        for i in piv:
            row=mat[i]
            expr=1<<len(base)
            while row:
                k=row.bit_length()-1
                if k not in base:
                    base[k]=(row,expr)
                    break
                r,x=base[k];row^=r;expr^=x
            assert row
        trace.append((name,len(allowed),len(base),len(states)))
        if not states:return [],trace
        if len(states)>200000:raise ValueError('Excessive remaining width')
    assert len(base)==n
    output=[]
    for state in states:
        data=[]
        for k in range(n):
            row,expr=base[k]
            rhs=reduce(xor,(state[i] for i in bits(expr)),0)
            data.append(reduce(xor,(data[i] for i in bits(row^(1<<k))),rhs))
        output.append(transpose(data,5))
    return sorted(output),trace

def cover(s,d,c,bound=37):
    S=rational_support(s,c,d)
    K=field(d)
    bad=[P for q in S for P in p.idealprimedec(K,q)]
    basis=[p.nfbasistoalg(K,p.nffactorback(K,g)) for g in p.bnfunits(K,bad)[0]]
    assert len(basis)==len(bad)+(2 if d>0 else 1)
    constraints=[]
    if d>0: constraints.append(('real',*real_constraint(s,c,basis,d)))
    for q in S+[q for q in primes(bound) if q not in S]:
        for j,P in enumerate(p.idealprimedec(K,q)):
            if q not in S and q**int(P[3])>max(150,bound):continue
            place=Place(K,P)
            item=place.constraint(s,c,basis)
            if item:constraints.append((f'{q}.{j}',*item))
    paths,trace=intersect(constraints.copy(),len(basis))
    for path in paths:
        for name,mat,allowed in constraints:
            assert tuple(sum(((z&m).bit_count()%2)<<i for i,z in enumerate(path)) for m in mat) in allowed
    return basis,paths,trace

if __name__=='__main__':
    for key in [(3,-1,-2),(3,2,1),(7,2,1),(8,-35,1),(18,13,1)]:
        basis,paths,trace=cover(*key)
        print(key,len(paths),max(t[-1] for t in trace),trace[:6],flush=True)
