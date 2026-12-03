"""Python 3.10+, standard library. Infinity has label 11."""
from itertools import combinations,product
from collections import Counter
from math import prod
p=11
D=frozenset(range(12))
def act(M,t):
    a,b,c,d=M
    x,y=(1,0) if t==11 else (t,1)
    h=(c*x+d*y)%p
    return (a*x+b*y)*pow(h,-1,p)%p if h else 11
def image(X,M):
    return frozenset(act(M,t) for t in X)
def design(seed):
    seen={frozenset(seed)}
    todo=list(seen)
    while todo:
        X=todo.pop()
        for m in [(1,1,0,1),(0,-1,1,0)]:
            Y=image(X,m)
            if Y not in seen:
                seen.add(Y)
                todo.append(Y)
    assert len(seen)==132 and all(D-X in seen for X in seen)
    counts=Counter(t for X in seen for t in combinations(sorted(X),5))
    assert len(counts)==792 and set(counts.values())=={1}
    blocks=[X for X in seen if 0 in X]
    for j,k in product(D,repeat=2):
        assert sum((1 if j in X else -1)*(1 if k in X else -1)
                   for X in blocks)==(66 if j==k else -6)
    return seen
A=(10,6,7,3) # action on slope b/a
B=design([0,1,2,3,4,6])
C=design([0,1,2,3,4,9])
assert not B&C
assert {image(X,A) for X in B}==C and {image(X,A) for X in C}==B
def Q(a,b):
    return (4*a*a+10*b*b)%p,a*b%p
def ratio(t):
    x,y=Q(0,1) if t==11 else Q(1,t)
    return y*pow((x+y)%p,-1,p)%p
def transversal(X):
    return len({ratio(t) for t in X})==6
def phases(X):
    hits=[]
    for j in range(12):
        if transversal(X):
            hits.append(j)
        X=image(X,A)
    return hits
for family in [B,C]:
    assert sum(map(transversal,family))==12
    assert max(len(phases(X)) for X in family)==2
assert phases(frozenset([4,6,7,8,9,11]))==[0,6]
assert set(map(ratio,D))=={0,1,3,4,5,10}
for t in D:
    assert {u for u in D if ratio(u)==ratio(t)}=={t,act((0,7,1,0),t)}
a,b=1,0
cycle=[]
for j in range(12):
    cycle.append(b*pow(a,-1,p)%p if a else 11)
    assert sum(Q(a,b))%p==4*(-1)**j%p
    a,b=(3*a+7*b)%p,(6*a+10*b)%p
assert set(cycle)==D and b==0
digits=Counter()
for a,b in product(range(p),repeat=2):
    r=sum(Q(a,b))%p
    assert r==4*((a+7*b)**2-2*(2*b)**2)%p
    assert (r==0)==(a==b==0)
    assert sum(Q(3*a+7*b,6*a+10*b))%p==(-r)%p
    if a or b:
        digits[Q(a,b)]+=1
assert len(digits)==60 and set(digits.values())=={2}
def allowed(d01,d02):
    return d01 in digits and d02==tuple(-x%p for x in d01)
pairs=[(x,y) for x,y in product(product(range(p),repeat=2),repeat=2) if allowed(x,y)]
assert len(pairs)==60
print('Pell slopes',cycle,'where 11 means infinity')
print('Two Witt designs verified. Twelve transversal hexads per design.')
print('Leading digit pairs allowed:',len(pairs),'of',p**4)
