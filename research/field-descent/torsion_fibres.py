"""Exceptional fibres of simultaneous torsion translations on the two quotients."""
from survey import torsion_points,key
from fractions import Fraction

def exceptional(model,layers):
    K=model.K;p=K.p
    # PARI variable order x > u > v. v is the number field generator.
    u=p('u'); V=p('x')
    # Register a variable above v but below x, independently of prior PARI allocations.
    u=p.varhigher('U',K.v)
    V=p.varhigher('V',u)
    def translation(l):
        c=list(map(int,l['cubic']))
        E=p.ellinit([0,c[2],0,c[1],c[0]],K.nf)
        f=p.Polrev(c,u)
        xs={key(pt[0]):pt[0] for pt in torsion_points(K,E) if len(pt)>1}
        arr=[V-u]
        for t in xs.values():
            ft=p.subst(f,u,t)
            A=(u-t)**2*(V+c[2]+u+t)-f-ft
            B=A**2-4*ft*f
            # Divide in the rational-function field to cancel the U=t base locus.
            arr.append(B/(u-t)**2)
        return arr
    one,two=map(translation,layers[:2])
    slopes={}
    for i,A in enumerate(one):
        for j,B in enumerate(two):
            if i==j==0:continue
            res=p.polresultant(A,B,V)
            if res==0:raise ArithmeticError('Positive dimensional intersection of translated images')
            poly=p.subst(res,u,K.x)
            for val in K.roots(poly):slopes[key(val)]=val
    first=layers[0];L=K.element(first['L']);r=K.element(first['r']);k=K.element(first['k'])
    pairs=set()
    for val in slopes.values():
        for z in K.roots(K.x**2-val/L*K.x+k):
            for xx,yy in model.direct(z+r):pairs.add((key(xx),key(yy)))
    return dict(torsion_abscissa_counts=[len(one)-1,len(two)-1],tested_slopes=sorted(slopes),affine_points=sorted(pairs))
