"""Determine all Gaussian points on the smooth projective normalization of y^2=f(U/V).

Input JSON has numerator and denominator coefficient lists in ascending powers.
A coefficient is a rational integer/string or [real, imaginary] of such values.
Call with a file path or --power m for R(x)=x^m. Requires SymPy.
"""
import argparse
from fractions import Fraction
import json
from math import lcm
from pathlib import Path

from sympy import I, Poly, QQ_I, Rational, symbols, sympify

X = symbols("x")
Y = symbols("y")
LEVELS = ((0, 1), (1, 1), (-1, 1), (I, 1), (-I, 1), (8, 181), (Rational(7,9), Rational(173,243)))


def coefficient(val):
    if isinstance(val, list):
        if len(val) != 2:
            raise ValueError("Gaussian coefficients must be [real, imaginary]")
        return Rational(val[0]) + I * Rational(val[1])
    return Rational(val)


def polynomial(vals):
    if not isinstance(vals, list) or not vals:
        raise ValueError("Expected a nonempty coefficient list in ascending powers")
    return Poly.from_list([coefficient(v) for v in reversed(vals)], X, domain=QQ_I)


def pair(value):
    a,b = value.as_real_imag()
    return [str(a),str(b)]


def height_squared(x):
    """Use a reduced Gaussian quotient. Its numerator and denominator norms are integers."""
    a,b = (Fraction(n) for n in pair(x))
    den=lcm(a.denominator,b.denominator)
    n=(int(a*den),int(b*den))
    d=(den,0)
    def divide(v,w):
        size=w[0]**2+w[1]**2
        return (Fraction(v[0]*w[0]+v[1]*w[1],size),
                Fraction(v[1]*w[0]-v[0]*w[1],size))
    left,right=n,d
    while right!=(0,0):
        az,bz=(round(z) for z in divide(left,right))
        rest=(left[0]-az*right[0]+bz*right[1], left[1]-az*right[1]-bz*right[0])
        left,right=right,rest
    return max(n[0]**2+n[1]**2,den**2)//(left[0]**2+left[1]**2)


def census(u,v):
    if v.is_zero:
        raise ValueError("The denominator must be nonzero")
    common=u.gcd(v)
    u,v=u.exquo(common),v.exquo(common)
    if max(u.degree(),v.degree())<=0:
        raise ValueError("The rational map must be nonconstant")
    points=[]
    def record(x,kind,**kw):
        points.append(dict(x="infinity" if x is None else pair(x),kind=kind,
                           x_height_squared=1 if x is None else height_squared(x),**kw))
    def finite_level(x,y):
        for yy in (y,-y):
            record(x,"finite ordinate",y=pair(Rational(yy) if isinstance(yy,int) else yy))
    def at_pole(x,m,c):
        if m%2:
            record(x,"ramified above base infinity",pole_order=int(m))
        else:
            c=QQ_I.to_sympy(QQ_I.from_sympy(c**5))
            for z in Poly(Y**2-c,Y,domain=QQ_I).ground_roots():
                record(x,"unramified above base infinity",pole_order=int(m),normalized_ordinate=pair(z))
    for level,y in LEVELS:
        q=u-v.mul_ground(level)
        for x in q.ground_roots():
            finite_level(x,y)
    for x,m in v.ground_roots().items():
        # With local parameter t=X−x, V=t^m * unit.
        unit=v.exquo(Poly(X-x,X,domain=QQ_I)**m).eval(x)
        at_pole(x,m,u.eval(x)/unit)
    du,dv=u.degree(),v.degree()
    if du>dv:
        at_pole(None,du-dv,u.LC()/v.LC())
    else:
        value=0 if du<dv else u.LC()/v.LC()
        for level,y in LEVELS:
            if QQ_I.convert(level)==QQ_I.convert(value):
                finite_level(None,y)
    return dict(count=len(points),max_x_height_squared=max((r["x_height_squared"] for r in points),default=1),
                points=points)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('file',nargs='?',type=Path)
    group.add_argument('--power',type=int)
    args=ap.parse_args()
    if args.power is not None:
        if args.power<1:ap.error('power must be positive')
        u,v=Poly(X**args.power,X,domain=QQ_I),Poly(1,X,domain=QQ_I)
    else:
        d=json.loads(args.file.read_text())
        u,v=polynomial(d['numerator']),polynomial(d['denominator'])
    print(json.dumps(census(u,v),indent=2))

if __name__=='__main__':
    main()
