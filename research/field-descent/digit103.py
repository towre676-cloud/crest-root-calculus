"""Finite checks for the rank-one numerator congruence in SEEDS.md. Run without -O."""
from collections import Counter
from fractions import Fraction as Q
from math import prod, inf
import json
from rational import p, x, factors, sf

ROOTS = (0, 245055, 1800511, 2015775, 14810655)
CLASS = (255, -241, -31, -110670, -14)
COEFF = (3569367855, -4062349261, 500161037, -7179631)
STEP = 245055
BAD = (2, 3, 5, 7, 17, 31, 241)
WITNESSES = [
    (-3851983, 43349799808),
    ('-2483862804859703795048624335/32542064680098432001',
     '25347493141428731034167124355764873244800/185638331304799817092294133249')
]

def double(pair, model):
    X, Y = pair
    _, a, _, b, c = model
    return ((X*X-b*Y**2)**2-4*c*(2*X+a*Y)*Y**3,
            4*Y*(X**3+a*X*X*Y+b*X*Y**2+c*Y**3))

def quadruple(A, B, data):
    model, lead, r = data
    pair = (lead*A**2-r*B**2, 16*B**2)
    return double(double(pair, model), model)

def disk(poly, q, center, depth):
    # Every value lies in constant + q^precision Z_q, by direct substitution.
    g = p.subst(poly, x, center+q**depth*x)
    precision = min((int(p.valuation(k, q)) for k in list(g.Vec())[:-1] if k), default=inf)
    constant = int(g.polcoef(0))
    order = int(p.valuation(constant, q)) if constant else inf
    return constant, order, precision

def possible_square(ball, q):
    c, order, precision = ball
    if order >= precision:
        return True
    if order % 2:
        return False
    unit = c // q**order
    if q == 2:
        return unit % (2**min(3, precision-order)) == 1
    return pow(unit, (q-1)//2, q) == 1

def partition(q, models):
    counts = Counter()
    max_depth = 0
    contents = set()
    for reverse in (False, True):
        A, B = (1, x) if reverse else (x, 1)
        forms = [quadruple(A, B, models[0]), quadruple(B, A, models[1])]
        conditions = [(STEP*A**2-b*B**2)*d for b,d in zip(ROOTS, CLASS)]
        stack = [(0, int(reverse))]
        while stack:
            center, depth = stack.pop()
            max_depth = max(depth, max_depth)
            if any(not possible_square(disk(f,q,center,depth),q) for f in conditions):
                counts['excluded'] += 1
                continue
            weights = []
            for pair in forms:
                balls = [disk(f,q,center,depth) for f in pair]
                weight = min(b[1] for b in balls)
                if weight >= min(b[2] for b in balls):
                    break
                weights.append(weight)
            if len(weights) == 2:
                contents.add(tuple(weights))
                counts['retained'] += 1
            else:
                if depth >= 30:
                    raise ArithmeticError('Inconclusive content disk')
                counts['split'] += 1
                stack.extend((center+j*q**depth,depth+1) for j in range(q))
    assert len(contents) == 1
    return dict(content=contents.pop(), depth=max_depth, **counts)

def check():
    assert __debug__
    assert STEP == CLASS[0]*31**2
    triple = (1,3,4)
    h = sf(prod(CLASS[i] for i in triple))
    assert 62489025**2*p.Polrev(COEFF) == h*prod(STEP*x-ROOTS[i] for i in triple)
    squares = {t*t%11 for t in range(11)}
    assert len({d%11 in squares for d in CLASS}) == 2 and all(d%11 for d in CLASS)
    residues = [t for t in range(11) if all((t-b)*d%11 in squares for b,d in zip(ROOTS,CLASS))]
    assert residues == [STEP%11] and sum(COEFF) == 0 and sum(i*a for i,a in enumerate(COEFF))%11
    models, results = [], []
    for i, coeff in enumerate((COEFF, COEFF[::-1])):
        a0,a2,a4,lead = coeff
        r = (-166720351,1354116415)[i]
        F = p.subst(p.Polrev([lead**2*a0,lead*a2,a4,1]),x,16*x+r)/4096
        model = [0,int(F.polcoef(2)),0,int(F.polcoef(1)),int(F.polcoef(0))]
        assert F == p.Polrev([model[4],model[3],model[1],1])
        E = p.ellinit(model)
        assert list(p.ellminimalmodel(E)[:5]) == model
        assert set(factors(int(E.disc())*16*lead)) == set(BAD)
        tamagawa = [int(p.elllocalred(E,q)[3]) for q in BAD]
        assert all(4%c == 0 for c in tamagawa)
        rank = list(map(int,p.ellrank(E)[:2]))
        G = p([p(z) for z in WITNESSES[i]])
        assert rank == [1,1] and p.ellisoncurve(E,G) and p.ellorder(E,G) == 0
        M = int(p.ellcard(E,11))
        assert M%4 == 0
        value = p.ellmul(E,G,M)[0]
        X = Q(int(value.numerator()), int(value.denominator()))
        assert X.denominator%121 == 0 and (X.denominator//121)%11
        w = X.numerator*pow(X.denominator//121,-1,11)%11
        digit = (1-pow(X.numerator,10,121))//11%11
        T = (lead-r)//16
        assert 16*T == lead-r and p.subst(F,x,T) == 0
        deriv = int(p.subst(F.deriv(),x,T))%11
        coefficient = digit*w*16*lead**2*pow(4**6*deriv**2,-1,11)%11
        models.append((model,lead,r))
        results.append(dict(model=model,tamagawa=tamagawa,rank=rank,M=M,T=T,
                            derivative=deriv,w=w,digit=digit,coefficient=coefficient))
    parts = {q:partition(q,models) for q in BAD}
    for i, model in enumerate(models):
        N, denominator = quadruple(1,1,model)
        assert denominator == 0 and abs(N) == prod(q**v['content'][i] for q,v in parts.items())
    assert [r['coefficient'] for r in results] == [3,9]
    return dict(t_mod_11=residues,quotients=results,local_contents=parts)

if __name__ == '__main__':
    print(json.dumps(check(),indent=2))
