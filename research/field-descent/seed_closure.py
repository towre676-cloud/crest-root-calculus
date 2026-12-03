"""Finish the two six-class orbits. The seed-8 analytic input is a stored QC receipt."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
import json
from rational import normalized, p, sf, solve, square, x
import digit103

ROOT = Path(__file__).resolve().parent
MODELS = {
    8: (144,3024,24587,97258,187811,141960),
    103: (57600,5356800,193708079,3430092898,29886621839,102845188320)
}
TARGETS = {'8_1.json':8, '5_2.json':8, '13_-3.json':8, '103_1.json':103}

def transform(classes, matrix, roots):
    def form(a,b):
        if not a:
            return b
        return a*classes[roots.index(Q(-b,a))]
    a,b,c,d = matrix
    return tuple(sf(form(a-r*c,b-r*d)*form(c,d)) for r in roots)

def multiply(left,right):
    a,b,c,d = left
    e,f,g,h = right
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h

def qc8(roots, ds):
    assert roots == (0,735,1183,1575,2535)
    models = [(3,8,(0,2,4),480,(-15435,-31773,24168,23040)),
              (0,1,(1,3,4),225,(-22607130,810446,-8398,26))]
    for anchor,u,triple,scale,coeff in models:
        t = roots[anchor]+ds[anchor]*u*u*x
        assert scale**2*p.Polrev(coeff) == sf(prod(ds[j] for j in triple))*prod(t-roots[j] for j in triple)
        for a,b,c,d in (coeff,coeff[::-1]):
            E = p.ellinit([0,c,0,d*b,d*d*a])
            assert E.disc()%17 and list(p.ellrank(E)[:2]) == [1,1]
    receipt = json.loads((ROOT/'ball-audit.json').read_text())
    assert receipt['first_disjoint_power'] == 9
    assert [receipt[k]['unknown'] for k in ('A','B')] == [232394,104673]
    exact = {int(t) for k in ('A','B') for t in receipt[k]['exact']}
    assert exact.difference(roots) == {5415}
    assert tuple(sf(5415-r) for r in roots) == ds
    return {5415}

@lru_cache(None)
def certified(seed):
    if not __debug__:
        raise RuntimeError('Assertions are required')
    f = MODELS[seed]
    roots,d,o,m = normalized(f)
    L = f[-1]
    record = solve(f)
    s = 4 if seed == 8 else 16
    representative = (15,130,2,15,5) if seed == 8 else digit103.CLASS
    assert record['classes'] == (15 if seed == 8 else 9)
    assert len(record['witnesses']) == record['classes']-6
    sextic = sum(a*(x-s)**(6-i) for i,a in enumerate(f))
    assert p.subst(sextic,x,1-x) == sextic == (1-x)**6*p.subst(sextic,x,1/(1-x))
    chart = (s*m,s*o+L,m,o)
    a,b,c,e = chart
    inverse = (e,-b,-c,a)
    matrices = [multiply(inverse,multiply(g,chart)) for g in [(0,1,-1,1),(-1,1,0,1)]]
    orbit = {representative}
    for _ in range(6):
        orbit |= {transform(ds,g,roots) for g in matrices for ds in orbit}
    assert len(orbit) == 6 and orbit == set(record['unresolved'])
    xs = set(map(Q,record['finite_x']))
    assert len(xs) == 8
    if seed == 103:
        assert roots == digit103.ROOTS and d == 241
        digit103.check()
    else:
        for t in qc8(roots,representative):
            vs = {s+Q(L,m*t+o)}
            for _ in range(6):
                vs |= {1-z for z in vs} | {1/(1-z) for z in vs}
            assert len(vs) == 6
            xs.update(1/(z-s) for z in vs)
    assert len(xs) == (14 if seed == 8 else 8)
    assert all(square(sum(a*z**i for i,a in enumerate(f))) for z in xs)
    return sorted(xs)

def transfer(evidence, f, twist):
    seed = TARGETS[evidence]
    base = MODELS[seed]
    ratio = Q(twist*f[-1],base[-1])
    assert ratio and square(ratio) and tuple(twist*a for a in f) == tuple(ratio*a for a in base)
    return certified(seed)

if __name__ == '__main__':
    for seed in MODELS:
        xs = certified(seed)
        print(seed,2*len(xs)-4,'projective points, finite x:',*xs)
