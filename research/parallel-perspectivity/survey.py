"""Exact parallel projections on a finite K-coordinate window and elliptic certificates."""
import argparse
from fractions import Fraction
from itertools import product
from math import gcd, lcm
import json
from pathlib import Path
from cypari2 import Pari, PariError


def key(value):
    return str(value.lift())


def integers(row):
    if not isinstance(row,list) or not row or any(type(n) is not int for n in row):
        raise ValueError('Use nonempty arrays of integer coefficients.')
    return row


class Field:
    def __init__(self,coefficients):
        self.p=Pari()
        p=self.p
        p.allocatemem(32_000_000,1024_000_000,silent=True)
        self.x=p('x')
        self.v=p('v')
        f=integers(coefficients)
        if len(f)<2 or f[-1]!=1:
            raise ValueError('Give a monic irreducible field polynomial, ascending coefficients.')
        self.degree=len(f)-1
        self.pol=p.Polrev(f,self.v)
        if not p.polisirreducible(self.pol):
            raise ValueError('The field polynomial is reducible.')
        self.nf=p.nfinit(self.pol) if self.degree>1 else None
        self.theta=p.Mod(self.v,self.pol) if self.degree>1 else p(-f[0])
        self.characters=None
        if self.degree==1:
            self.characters=[]
        elif self.degree==2:
            self.characters=[int(p.nfdisc(self.pol))]
        elif self.degree & (self.degree-1)==0:
            subfields=p.nfsubfields(self.pol,2)
            chars=sorted({int(p.nfdisc(s[0])) for s in subfields})
            if len(chars)==self.degree-1:
                self.characters=chars

    def element(self,value):
        if type(value) is int:
            return self.p(value)
        if isinstance(value,str):
            a=Fraction(value)
            return self.p(a.numerator)/a.denominator
        d=1
        if isinstance(value,dict):
            d=value['denominator']
            if type(d) is not int or d<=0:
                raise ValueError('Denominators must be positive integers.')
            value=value['numerators']
        coeff=integers(value)
        if len(coeff)>self.degree:
            raise ValueError('A coefficient exceeds the power basis.')
        return self.p.subst(self.p.Polrev(coeff,self.v),self.v,self.theta)/d

    def roots(self,f):
        if f==0:
            raise ValueError('A vertical or horizontal component needs separate handling.')
        if f.poldegree()<1:
            return []
        return list(self.p.nfroots(self.nf,f))

    def window(self,H,max_inputs):
        if H<1 or max_inputs<1:
            raise ValueError('The window and budget must be positive.')
        upper=H*(2*H+1)**self.degree
        if upper>max_inputs:
            raise ValueError(f'This box has up to {upper} tuples. Set --max-inputs accordingly or reduce --window.')
        values={}
        for den in range(1,H+1):
            for ns in product(range(-H,H+1),repeat=self.degree):
                if gcd(den,*ns)==1:
                    v=self.element({'numerators':list(ns),'denominator':den})
                    values[key(v)]=v
        return values


class Model:
    def __init__(self,K,data):
        self.K=K
        # F = sum_x A_i(Y) X^i. Y is the active PARI polynomial variable x.
        y=K.x
        self.f=None
        if 'f' in data:
            self.f=K.p.Polrev([K.element(c) for c in data['f']],y)
            n=int(self.f.poldegree())
            if n<5 or n%2!=1 or K.p.gcd(self.f,self.f.deriv()).poldegree()>0:
                raise ValueError('Expected a squarefree odd-degree hyperelliptic model of genus at least two.')
            self.rows=[-self.f.polcoef(i) for i in range(n+1)]
            self.rows[0]+=y*y
        else:
            self.rows=[K.p.Polrev([K.element(c) for c in row],y) for row in data['F']]
            if not self.rows:
                raise ValueError('Empty model.')
            top=max(a.poldegree() for a in self.rows)
            if top<1 or self.rows[0].polcoef(top)!=1 or any(a.polcoef(top)!=0 for a in self.rows[1:]):
                raise ValueError('Plane input must be monic in the vertical coordinate.')

    def vertical(self,x):
        return eval_rows(self.rows,x)

    def direct(self,x):
        return [(x,y) for y in self.K.roots(self.vertical(x))]

    def remainder(self,r,k,t):
        # Reduce F(r+Z,Y) mod Z²-tZ+k, retaining a(Y) Z+b(Y).
        a=b=self.K.p(0)
        for c in reversed(self.rows):
            a,b=(r+t)*a+b,r*b-k*a+c
        return a,b,b*b+t*a*b+k*a*a

    def fibre(self,r,k,t):
        a,b,resultant=self.remainder(r,k,t)
        pairs=[]
        for y in self.K.roots(resultant):
            aa=self.K.p.subst(a,self.K.x,y)
            bb=self.K.p.subst(b,self.K.x,y)
            if aa:
                zs=[-bb/aa]
            elif bb==0:
                zs=self.K.roots(self.K.x**2-t*self.K.x+k)
            else:
                continue
            for z in zs:
                x=r+z
                if z*z-t*z+k==0 and self.K.p.subst(self.vertical(x),self.K.x,y)==0:
                    pairs.append((x,y))
        return pairs


def eval_rows(rows,x):
    v=0
    for a in reversed(rows):
        v=v*x+a
    return v


def points(pairs):
    return {(key(x),key(y)) for x,y in pairs}


def bounded(model,window,pencils):
    K=model.K
    direct=points(pt for x in window.values() for pt in model.direct(x))
    layers=[]
    common=None
    for r,k in pencils:
        slopes={}
        for x in window.values():
            z=x-r
            if z:
                t=z+k/z
                slopes[key(t)]=t
        # The projective pole fibre also contains infinity. Count it separately.
        finite=points(model.direct(r)) if key(r) in window else set()
        occupied=[]
        for t in slopes.values():
            lift=points(model.fibre(r,k,t))
            if lift:
                occupied.append(key(t))
                finite.update(lift)
        in_box={pt for pt in finite if pt[0] in window}
        if in_box!=direct:
            raise ArithmeticError('Resultant-fibre replay disagrees with direct vertical enumeration.')
        common=finite if common is None else common & finite
        layers.append(dict(center=[key(r),key(k)],finite_slopes=len(slopes),
                           occupied_finite_slopes=sorted(occupied),outside_box=len(finite-in_box),
                           pole_x_in_box=key(r) in window))
    return dict(abscissae=len(window),points=sorted(direct),layers=layers,
                common_finite_points_outside_box=sorted((common or set())-direct),
                direct_and_all_projections_agree=True)


def parallel_overlay(model,window,pole,first_k,direct_points):
    K=model.K
    n=len(model.rows)-1
    # Distinct positive integers in characteristic zero give distinct mates for every x != pole.
    # The arbitrary input pencil parameters may live in K, so keep the offset away from zero.
    ks=[]
    offset=0
    while len(ks)<n+1:
        k=first_k+offset
        if k!=0: ks.append(k)
        offset+=1
    sizes=[0]*len(ks)
    recovered=set()
    cache={}
    for x in window.values():
        z=x-pole
        if not z:
            ys={key(y) for _,y in model.direct(x)}
            for j in range(len(ks)): sizes[j]+=len(ys)
        else:
            ys=None
            for j,k in enumerate(ks):
                t=z+k/z
                address=(j,key(t))
                if address not in cache:
                    _,_,norm=model.remainder(pole,k,t)
                    cache[address]={key(y) for y in K.roots(norm)}
                ys=cache[address] if ys is None else ys & cache[address]
                sizes[j]+=len(ys)
        recovered.update((key(x),y) for y in ys)
    if recovered!=set(map(tuple,direct_points)):
        raise ArithmeticError('Unfiltered eliminant intersection disagrees with the source.')
    return dict(pole=key(pole),mirror_parameters=[key(k) for k in ks],
                survivors_after_each_layer=sizes,distinct_resultants=len(cache),all_vertical_coordinates=True)

def rational(value):
    return value.lift().poldegree()<=0


def subfield_rank(K,E):
    p=K.p
    if K.characters is None or not all(rational(E[i]) for i in range(5)):
        return None
    base=p.ellinit([p(E[i].lift().polcoef(0)) for i in range(5)])
    terms=[p.ellrank(base)]
    for disc in K.characters:
        terms.append(p.ellrank(p.elltwist(base,disc)))
    return [[int(t[0]),int(t[1])] for t in terms]


def torsion_points(K,E):
    p=K.p
    size,orders,generators=p.elltors(E)
    pts=[p([0])]
    for n,g in zip(orders,generators):
        pts=[p.elladd(E,v,p.ellmul(E,g,j)) for v in pts for j in range(int(n))]
    if len({str(v) for v in pts})!=int(size):
        raise ArithmeticError('Torsion enumeration was incomplete.')
    return pts


def global_images(model,window_points):
    K=model.K;p=K.p;x=K.x;f=model.f
    if f is None or f.poldegree()!=5:
        return dict(status='open',reason='Global quotient engine covers smooth odd quintics.')
    layers=[];seen=[];directions=0;geometric=0
    # Infinity is a K-rational branch. A fixed-point-free branch pairing must send
    # it to a finite K-root r, forcing the involution z -> k/z in z=x-r.
    for r in K.roots(f):
        shifted=p.subst(f,x,x+r)
        H=p.divrem(shifted,x)[0]
        L=H.polcoef(4)
        const=H.polcoef(0)
        for k in K.roots(x**4-(const/L)**2):
            if any(H.polcoef(4-i)*k**(4-i)!=(const/L)*H.polcoef(i) for i in range(5)):
                continue
            if p.gcd(H,x*x-k).poldegree()>0:
                continue
            geometric+=1
            if const!=L*k*k:
                continue
            qs=K.roots(x*x-k)
            if not qs:
                continue
            directions+=1
            for q in qs:
                h3=H.polcoef(3);h2=H.polcoef(2)-2*k*L
                cubic=(x+2*q*L)*(x*x+h3*x+L*h2)
                E=p.ellinit([0,cubic.polcoef(2),0,cubic.polcoef(1),cubic.polcoef(0)],K.nf)
                if not len(E):
                    raise ArithmeticError('Singular elliptic target.')
                # Verify the full rational-function identity before using the image.
                t=x+k/x
                W2=L**2*shifted*(x+q)**2/x**4
                if W2!=p.subst(cubic,x,L*t):
                    raise ArithmeticError('Quotient identity failed.')
                layer=dict(r=key(r),k=key(k),q=key(q),L=key(L),
                           cubic=[key(cubic.polcoef(i)) for i in range(4)],rank_terms=None)
                layers.append(layer)
                try:
                    rank=subfield_rank(K,E)
                    layer['rank_terms']=rank
                    if rank is None or any(hi for lo,hi in rank):
                        continue
                    ts=torsion_points(K,E)
                except PariError as error:
                    layer['arithmetic_error']=str(error)
                    continue
                slopes={key(pt[0]/L):pt[0]/L for pt in ts if len(pt)>1}
                candidates={key(r):r}
                for sv in slopes.values():
                    for z in K.roots(x*x-sv*x+k):
                        candidates[key(z+r)]=z+r
                census=points(pt for v in candidates.values() for pt in model.direct(v))
                if not set(map(tuple,window_points)).issubset(census):
                    raise ArithmeticError('A finite image lost a known point.')
                layer.update(torsion_order=len(ts),finite_image_slopes=sorted(slopes),
                             complete_affine_count=len(census))
                if seen and seen[0]!=census:
                    raise ArithmeticError('Independent complete projections disagree.')
                seen.append(census)
    base=dict(branch_pair_centers_over_K=geometric,liftable_centers=directions,
              quotient_layers=layers,complete_projections=len(seen))
    if not seen:
        return dict(base,status='open',reason='No lifted quotient supplied a certified finite Mordell–Weil image.')
    pts=seen[0]
    # q clears denominators of every power-basis coordinate of every affine x.
    # This is a valid common denominator in O_K since theta is integral.
    den=1;abscissae={pt[0] for pt in pts}
    height_bound=1
    for v in candidates.values():
        if key(v) not in abscissae:
            continue
        for i in range(K.degree):
            den=lcm(den,int(v.lift().polcoef(i).denominator()))
        if rational(v):
            h=Fraction(key(v))
            bound=max(abs(h.numerator),h.denominator)
        else:
            minimal=p.minpoly(v)
            coeff=[Fraction(str(c)) for c in minimal.Vec()]
            scale=lcm(*(c.denominator for c in coeff))
            size=sum(abs(int(scale*c)) for c in coeff)
            degree=len(coeff)-1
            # The primitive minimal polynomial has Mahler measure at most its L1 norm.
            lo,hi=0,1
            while hi**degree<size:
                hi*=2
            while hi-lo>1:
                mid=(hi+lo)//2
                if mid**degree>=size: hi=mid
                else: lo=mid
            bound=hi
        height_bound=max(height_bound,bound)
    return dict(base,status='complete',affine_points=sorted(pts),infinity=1,
                total=len(pts)+1,abscissae=sorted(abscissae),common_denominator=den,abscissa_height_bound=height_bound)


def survey(job,H=1,max_inputs=100000):
    K=Field(job['field'])
    model=Model(K,job['model'])
    pencils=[(K.element(r),K.element(k)) for r,k in job['pencils']]
    if len(pencils)<2 or any(k==0 for r,k in pencils) or len({(key(r),key(k)) for r,k in pencils})!=len(pencils):
        raise ValueError('Supply at least two distinct pencils with nonzero k.')
    win=K.window(H,max_inputs)
    audit=bounded(model,win,pencils)
    audit['parallel_overlay']=parallel_overlay(model,win,*pencils[0],audit['points'])
    return dict(format='parallel-perspectivity-receipt-v1',job=job,window=H,quadratic_character_discriminants=K.characters,pari=str(K.p('version()')),
                bounded=audit,global_result=global_images(model,audit['points']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('job',type=Path);parser.add_argument('--window',type=int,default=1)
    parser.add_argument('--max-inputs',type=int,default=100000)
    args=parser.parse_args()
    print(json.dumps(survey(json.loads(args.job.read_text()),args.window,args.max_inputs),indent=2))
