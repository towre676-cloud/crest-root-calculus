"""Decide whether a given hyperelliptic curve over Q(i) maps to y²=x⁵−x+1.

Input JSON has 'curve' with the coefficients of a squarefree polynomial, constant
term first. A coefficient is rational or a pair [real,imaginary]. On a recognized
curve, return its full Q(i)-point set. Exact coefficient elimination can be expensive.
"""
import argparse
import json
from pathlib import Path
from sympy import I, Poly, QQ_I, Symbol, symbols, groebner, resultant
from gaussian_pullback import X,Y,LEVELS,polynomial,pair,height_squared


def rational_zeros(equations, variables):
    """Solve a finite polynomial system over Q(i) by elimination and exact linear factors."""
    if not variables:
        if all(e.expand()==0 for e in equations):
            yield {}
        return
    gb=groebner(equations,*variables,order='lex',domain=QQ_I)
    if gb.contains(1 + 0*X):
        return
    if not gb.is_zero_dimensional:
        raise ArithmeticError('Expected a finite coefficient scheme; cannot certify this chart.')
    last=variables[-1]
    elimination=[p.as_expr() for p in gb.polys if p.as_expr().free_symbols<={last}]
    if not elimination:
        raise ArithmeticError('Missing eliminant.')
    univariate=Poly(elimination[0],last,domain=QQ_I)
    for root in univariate.ground_roots():
        reduced=[p.as_expr().subs(last,root) for p in gb.polys]
        for solution in rational_zeros(reduced,variables[:-1]):
            yield {**solution,last:root}


def polynomial_composition(F):
    """Recognize F=f(P) from its leading coefficients, and verify the full identity."""
    degree=F.degree()
    if degree%5:
        return
    m=degree//5
    for a in Poly(Y**5-F.LC(),Y,domain=QQ_I).ground_roots():
        p=Poly(a*X**m,X,domain=QQ_I)
        for j in reversed(range(m)):
            residual=(F-(p**5-p+Poly(1,X,domain=QQ_I))).nth(4*m+j)
            p+=Poly(residual*X**j/(5*a**4),X,domain=QQ_I)
        if p**5-p+Poly(1,X,domain=QQ_I)==F:
            return p,Poly(1,X,domain=QQ_I),Poly(1,X,domain=QQ_I)


def recover(F):
    if F.degree()<5 or F.gcd(F.diff()).degree()!=0:
        raise ValueError('Expected squarefree F of degree at least 5.')
    fast=polynomial_composition(F)
    if fast:
        return fast
    genus=(F.degree()-1)//2
    rational_branch=list(F.ground_roots()) + ([None] if F.degree()%2 else [])
    for d in range(1,genus):
        if d==1 and (genus!=2 or len(rational_branch)!=1):
            continue
        for vdeg in range(d+1):
            if d==1 and vdeg!=int(rational_branch[0] is not None):
                continue
            for udeg in range(d+1):
                if max(udeg,vdeg)!=d:
                    continue
                max_w=(max(vdeg+5*udeg,5*vdeg+udeg,6*vdeg)-F.degree())//2
                if max_w<0:
                    continue
                u=symbols('u:'+str(udeg+1))
                v=symbols('v:'+str(vdeg))
                w=symbols('w:'+str(max_w+1))
                k=Symbol('inverse')
                U=sum(a*X**j for j,a in enumerate(u))
                V=X**vdeg+sum(a*X**j for j,a in enumerate(v))
                W=sum(a*X**j for j,a in enumerate(w))
                eq=Poly(F.as_expr()*W**2-V*(U**5-U*V**4+V**5),X).all_coeffs()
                if d==1 and vdeg==1:
                    eq.append(V.subs(X,rational_branch[0]))
                eq.append(k*u[-1]*resultant(U,V,X)-1)
                variables=(k,*u,*v,*w)
                for sol in rational_zeros(eq,variables):
                    out=tuple(Poly(expr.subs(sol),X,domain=QQ_I) for expr in (U,V,W))
                    A,B,C=out
                    assert A.gcd(B).degree()==0 and F*C**2==B*(A**5-A*B**4+B**5)
                    return out


def census_on_input(F,model):
    U,V,W=model
    candidates=set(V.ground_roots())
    for x0,_ in LEVELS:
        candidates.update((U-V.mul_ground(x0)).ground_roots())
    rows=[]
    for x in sorted(candidates,key=str):
        for y in Poly(Y**2-F.eval(x),Y,domain=QQ_I).ground_roots():
            rows.append(dict(x=pair(x),y=pair(y),x_height_squared=height_squared(x)))
    if F.degree()%2:
        rows.append(dict(x='infinity',branch='ramified',x_height_squared=1))
    else:
        for c in Poly(Y**2-F.LC(),Y,domain=QQ_I).ground_roots():
            rows.append(dict(x='infinity',normalized_ordinate=pair(c),x_height_squared=1))
    return rows


def run(vals):
    F=polynomial(vals)
    m=recover(F)
    if m is None:
        return dict(map_exists=False)
    rows=census_on_input(F,m)
    return dict(map_exists=True,map={k:[pair(p.nth(i)) for i in range(p.degree()+1)] for k,p in zip('UVW',m)},
                count=len(rows),max_x_height_squared=max([1]+[r['x_height_squared'] for r in rows]),points=rows)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('file',type=Path)
    opts=ap.parse_args()
    print(json.dumps(run(json.loads(opts.file.read_text())['curve']),indent=2))
