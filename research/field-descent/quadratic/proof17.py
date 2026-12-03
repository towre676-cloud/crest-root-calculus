"""Independent proof for the four inert-17 rows. Python 3.11+, cypari2 2.2.4."""
import json,sys,math
from itertools import product
from fractions import Fraction as Q
from cypari2 import Pari
if not __debug__: raise RuntimeError("Enable assertions")
P=Pari();P.allocatemem(160000000,800000000,silent=True)
x,t=P('x'),P('t')
p=17
def setup(seed):
    global s,d,D,F,S,a,b,c,K,theta,E,G,H,C,B,poly,KN
    if seed==7:
        s,d,C,B=12,-3,-1,-1
        F=[-17424,-1202256,-32251427,-423576602,-2736699371,-6981494520]
        a,b,c=2300365,910787328,-5289852801024
    else:
        assert seed==18
        s,d,C,B=7,-7,1,-2
        F=[1764,68796,1042397,7724782,28126601,40382160]
        a,b,c=-74215,9335088,5489031744
    D=-F[0]
    poly=t*t-C*t-B;theta=P.Mod(t,poly);K=P.bnfinit(poly,1)
    assert P.bnfcertify(K) and K.bnf_get_no()==1 and len(P.idealprimedec(K,p))==1
    E=P.ellinit([0,a,0,b,c])
    if seed==7:
        G=[-193248,-280193760]
        H=[-P(1224444553)/529,(2*theta+1)*1969307136342/12167]
    else:
        G=[128,-73960];H=[-98784,(2*theta-1)*15533784]
    S=sum(f*(x-s)**(6-i) for i,f in enumerate(F))
    u=D*x*(1-x)
    assert D**2*S==u**3+a*u**2+b*u+c
    assert S==P.subst(S,x,1/(1-x))*(1-x)**6==P.subst(S,x,1-x)
    assert int(P.poldisc(S))%p and D%p
    h=4*a*c-b*b
    f=x**3+a*x*x+b*x+c
    psi=3*x**4+4*a*x**3+6*b*x*x+12*c*x+h
    R=2*x**6+4*a*x**5+10*b*x**4+40*c*x**3+10*h*x*x+(4*a*h-8*b*c)*x+2*b*h-16*c*c
    KN={2:((x*x-b)**2-4*c*(2*x+a),4*f),3:(x*psi**2-4*f*R,psi**2)}
def forms(chart):
    A,Z=(x,P(1)) if chart==1 else (P(1),x)
    pairs=[]
    for i in range(3):
        N,L=D*A*(Z-A),Z*Z
        for j in [3,2,2]:
            N,L=[P.subst(f,x,N/L)*L**(j*j) for f in KN[j]]
        pairs.append((N,L))
        A,Z=Z,Z-A
    return pairs,S if chart==1 else P.subst(S,x,1/x)*x**6
def pair(z):
    z=P.lift(z)
    return int(z.polcoef(0)),int(z.polcoef(1))
def local(pr,charts):
    q,e,f=int(pr[0]),int(pr[2]),int(pr[3])
    gen=P.nfbasistoalg(K,P.bnfisprincipal(K,pr)[1])
    assert abs(P.norm(gen))==q**f
    pi=gen if e>1 else P(q)
    digits=[i+j*theta for i in range(q) for j in range(q if f>1 else 1)]
    red=P.nfmodprinit(K,pr)
    def residue(v):return P.nfmodpr(K,v,red)
    def val(v):return int(P.idealval(K,v,pr)) if v else 10**8
    def smooth(n,l):
        if not l:return bool(n)
        r=n/l
        return bool(3*r*r+2*a*r+b) or bool(q!=2 and r**3+a*r*r+b*r+c)
    def gauss(uv,z,h):
        vals=[list(P.subst(g,x,z+h*x).Vecrev()) for g in uv]
        m=min(val(y) for g in vals for y in g)
        scale=pi**m
        r=[]
        for g in vals:
            rr=[residue(y/scale) if y and val(y)==m else 0 for y in g]
            while len(rr)>1 and not rr[-1]:rr.pop()
            r.append(P.Polrev(rr))
        return m,r
    result=set();nodes=0
    for chart,(pairs,pol) in enumerate(charts,1):
        stack=[(P(0),0 if chart==1 else 1,[None]*3)]
        while stack:
            z,k,done=stack.pop();nodes+=1
            assert k<=20
            h=pi**k
            w=list(P.subst(pol,x,z+h*x).Vecrev())
            if w[0] and all(val(i)>=val(w[0])+(2*e+1 if q==2 else 1) for i in w[1:]):
                if not P.nfislocalpower(K,pr,w[0],2):continue
                determined=True
            else:determined=False
            # An unresolved pair is reduced as a polynomial on the entire current disc.
            data=[gauss(uv,z,h) if done[i] is None else None for i,uv in enumerate(pairs)]
            for digit in digits:
                v=residue(digit); child=done.copy()
                for i,item in enumerate(data):
                    if item is None:continue
                    m,(n,l)=item
                    N,L=P.subst(n,x,v),P.subst(l,x,v)
                    if (N or L) and smooth(N,L):child[i]=m
                w0=z+h*digit
                if None not in child:
                    value=P.subst(pol,x,w0)
                    if not determined and value and val(value)+(2*e+1 if q==2 else 1)<=k+1:
                        if not P.nfislocalpower(K,pr,value,2):continue
                    elif not determined and k<9:
                        stack.append((w0,k+1,child));continue
                    result.add(tuple(4*m for m in child))
                else:stack.append((w0,k+1,child))
    print('place',q,pair(gen),nodes,len(result),flush=True)
    return [pair(gen),sorted(result)]
def locals_all(seed):
    setup(seed);charts=[forms(i) for i in (1,2)]
    places=[pr for q in P.factorint(abs(E.disc()))[0] for pr in P.idealprimedec(K,q)]
    out=[local(pr,charts) for pr in places]
    return out


M=p**6
one=(1,0);zero=(0,0)
def add(u,v):return ((u[0]+v[0])%M,(u[1]+v[1])%M)
def sub(u,v):return ((u[0]-v[0])%M,(u[1]-v[1])%M)
def scale(k,u):return (k*u[0]%M,k*u[1]%M)
def mul(u,v):
    h=u[1]*v[1]
    return ((u[0]*v[0]+B*h)%M,(u[0]*v[1]+u[1]*v[0]+C*h)%M)
def inv(u):
    w=(u[0]+C*u[1],-u[1])
    return scale(pow(mul(u,w)[0],-1,M),w)
def power(z,n):
    y=one
    while n:
        if n&1:y=mul(y,z)
        z=mul(z,z);n>>=1
    return y
def red(u,m):return u[0]%m,u[1]%m
def logunit(u):
    h=sub(power(u,288),one);assert red(h,p)==zero
    y=zero
    for i in range(5,0,-1):y=mul(h,sub((pow(i,-1,M),0),y))
    return scale(pow(288,-1,M),y)
def modpair(y):
    y=P.lift(y);return tuple(int(P.Mod(y.polcoef(i),M).lift()) for i in range(2))
def height(W):
    X,Y=W
    num=P.idealnumden(K,X)[0]
    n=P.nfbasistoalg(K,P.bnfisprincipal(K,num,3)[1])
    assert P.idealhnf(K,n)==num
    t0=modpair(-X/Y);assert red(t0,p)==zero
    z=add(t0,scale(a*pow(3,-1,M),power(t0,3)))
    return tuple(h//p for h in z),red(add(logunit(modpair(n)),scale(b*pow(6,-1,M),power(z,4))),p**5)
def basis():
    global U,V,HU,HV,HM,det
    assert all(int(P.ellrank(R)[1])==1 for R in (E,P.elltwist(E,d)))
    assert list(P.ellgroup(P.ellinit(E[:5],P.ffgen(p*p,'h'))))==[24,12]
    EK=P.ellinit(E[:5],K)
    assert P.ellisoncurve(EK,G) and P.ellisoncurve(EK,H)
    r,w=P.ellmul(EK,G,24),P.ellmul(EK,H,24)
    for q in P.factorint(abs(E.disc()))[0]:
        for pr in P.idealprimedec(K,q):
            for X,Y in (r,w):
                assert P.idealval(K,X,pr)<0 or P.idealval(K,3*X**2+2*a*X+b,pr)==0 or P.idealval(K,2*Y,pr)==0
    U,HU=height(r);V,HV=height(w);_,huv=height(P.elladd(EK,r,w))
    HM=sub(huv,add(HU,HV));det=pow(U[0]*V[1]-U[1]*V[0],-1,M)
    assert all(red(z,p)==zero for z in [HU,HV,HM])
    print('basis',red(U,p),red(V,p),HU,HV,huv,flush=True)
def quad(z):
    i=(z[0]*V[1]-z[1]*V[0])*det%M
    j=(U[0]*z[1]-U[1]*z[0])*det%M
    return add(add(scale(i*i,HU),scale(j*j,HV)),scale(i*j,HM))
def init17():
    global roots,coeffs
    roots={red(mul(z,z),p):z for z in product(range(p),repeat=2)}
    assert len(roots)==145
    coeffs={j:[[int(i)%M for i in f.Vecrev()] for f in KN[j]] for j in [2,3]}
def qfrom(u):
    # z^2/p^2 to four digits. Signs are immaterial.
    w=sub(u,scale(a*pow(3,-1,M),mul(u,u)))
    assert red(w,p*p)==zero
    w=tuple(i//(p*p) for i in w);k=1
    if w==zero:return zero
    if red(w,p)==zero:
        assert red(w,p*p)==zero
        w=tuple(i//(p*p) for i in w);k=p
    z=roots[red(w,p)]
    for i in range(2):z=scale(pow(2,-1,M),add(z,mul(w,inv(z))))
    z=scale(k,z)
    return sub(quad(z),scale(b*pow(6,-1,M)*p**4,power(z,4)))
def times(N,L,j):
    n=[one];l=[one];e=j*j
    for _ in range(e):n.append(mul(n[-1],N));l.append(mul(l[-1],L))
    vals=[mul(n[i],l[e-i]) for i in range(e+1)]
    out=[]
    for co in coeffs[j]:
        out.append(tuple(sum(z[i]*h for z,h in zip(vals,co))%M for i in (0,1)))
    return out
def images(ch,z):
    A,Z=(z,one) if ch==1 else (one,z)
    for _ in range(3):
        N,L=scale(D,mul(A,sub(Z,A))),mul(Z,Z)
        for j in (3,2,2,2):N,L=times(N,L,j)
        yield N,L
        A,Z=Z,sub(Z,A)
def fun(ch,z):
    vals=[sub(logunit(n),qfrom(mul(l,inv(n)))) for n,l in images(ch,z)]
    return sub(vals[1],vals[0])+sub(vals[2],vals[0])
def cut(y,r):return tuple(v%p**r for v in y)
def diff(y,z):return tuple(a-b for a,b in zip(y,z))
def rhs_data(places):
    raw=1
    entries={(0,0,0,0):()}
    for gen,patterns in places:
        raw*=len(patterns)
        lg=logunit(gen)
        steps={(m[1]-m[0],m[2]-m[0]) for m in patterns}
        nxt={}
        for e,u in entries.items():
            for h,k in steps:
                change=scale(h,lg)+scale(k,lg)
                new=cut(tuple(a+b for a,b in zip(e,change)),5)
                assert new not in nxt
                nxt[new]=u+((h,k),)
        entries=nxt
    print('content',raw,len(entries),flush=True)
    anchor=[]
    for N,L in forms(1)[0]:
        assert not P.subst(L,x,s)
        anchor.append(P.subst(N,x,s)**4)
    target=[]
    for (i,j),_ in places:
        prime=P.idealhnf(K,i+theta*j)
        pr=next(pr for pr in P.idealprimedec(K,int(P.idealnorm(K,prime)) if j else abs(i)) if P.idealhnf(K,pr)==prime)
        target.append(tuple(int(P.idealval(K,y/anchor[0],pr)) for y in anchor[1:]))
    f0=fun(1,(s,0))
    close=[v for k,v in entries.items() if cut(diff(k,f0),3)==(0,)*4]
    assert len(close)==1 and (s!=12 or (0,)*4 in entries)
    assert all(list(v)==target for v in close)
    print('deep branch RHS',len(close),flush=True)
    return [None]+[{cut(k,i) for k in entries} for i in range(1,6)]
def branch_v(w):
    u=scale(pow(F[-1],-1,M),mul(w,w))
    return add((s,0),sub(u,scale(F[-2]*pow(F[-1],-1,M),mul(u,u))))
digits=list(product(range(p),repeat=2))
def test_branch(rhs):
    values=[]
    for n,h in images(1,branch_v((p,0))):
        y=mul(h,inv(n))
        assert y[0]%p**2==0 and y[1]%p**3==0
        values.append(y[0]//p**2%p)
    assert len(set(values))==3 and 0 not in values and all(pow(i,8,p)==1 for i in values)
    assert all(red(quad(z),p*p)!=zero for z in digits[1:])
    print('branch leading squares',values)
    cur=[scale(p,z) for z in digits[1:]]
    for r in range(2,5):
        left=[w for w in cur if cut(fun(1,branch_v(w)),r) in rhs[r]]
        print('branch',r,len(cur),len(left),flush=True)
        if not left:break
        cur=[add(w,scale(p**r,z)) for w in left for z in digits]
    assert not left
def test_nonbranch(rhs):
    co=list(map(int,S.Vecrev()))
    good=[(2,zero)];branches=[]
    for z in digits:
        y=zero
        for i in co[::-1]:y=add(mul(y,z),(i,0))
        if red(y,p)==zero:branches.append(z)
        elif red(y,p) in roots:good.append((1,z))
    assert len(branches)==6 and len(good)==140
    counts=[]
    cur=[(ch,add(v,scale(p,u))) for ch,v in good for u in digits]
    for r in range(2,6):
        if r==2:left=[(ch,z) for ch,z in cur if cut(fun(ch,z),r) in rhs[r]]
        else:
            left=[];step=p**(r-1)
            for ch,v in cur:
                y=fun(ch,v)
                A=diff(fun(ch,add(v,(step,0))),y)
                B1=diff(fun(ch,add(v,(0,step))),y)
                for i,j in digits:
                    key=tuple((u+i*e+j*f)%p**r for u,e,f in zip(y,A,B1))
                    if key in rhs[r]:left.append((ch,add(v,(i*step,j*step))))
        counts.append(len(left))
        print('nonbranch',r,len(left),flush=True)
        cur=left
    centres=[(1,(2,0)),(1,(pow(2,-1,M),0)),(1,(-1,0)),(1,(0,-1)),(1,(1,1))] if s==12 else [(1,zero),(1,one),(2,zero)]
    assert counts==([1904,443,23,5] if s==12 else [1944,27,3,3])
    assert {(ch,red(z,p**3)) for ch,z in cur}=={(ch,red(z,p**3)) for ch,z in centres}
    for ch,z in centres:
        y=fun(ch,z)
        assert sum(cut(k,3)==cut(y,3) for k in rhs[5])==1
        if ch==1 and z[1]:assert cut(y,5)==(0,)*4
        h=p**3
        A=diff(fun(ch,add(z,(h,0))),y)
        B1=diff(fun(ch,add(z,(0,h))),y)
        assert all(v%h==0 for v in A+B1)
        # The two columns over F_17 are independent.
        cols=list(zip([j//h for j in A],[j//h for j in B1]))
        assert any((u*v-w*t0)%p for u,w in cols for t0,v in cols)
        print('centre',ch,red(z,p**3),'loss 0',flush=True)
    if s==12:
        for v in [-theta,1+theta]:
            assert v*v-v+1==0 and P.subst(S,x,v)==133**3 and not P.nfroots(K,x*x-133**3)

def transfer18():
    setup(18)
    poly4=x**4+4*x*x+144
    assert P.polisirreducible(poly4)
    assert sorted(int(P.nfdisc(y[0])) for y in P.nfsubfields(poly4,2))==[-35,-7,5]
    for m in (5,-35):assert int(P.ellrank(P.elltwist(E,m))[1])==0
    counts=[]
    for q in (29,71,151):
        assert P.isprime(q) and len(P.polrootsmod(poly4,q))==4
        assert int(P.poldisc(S)*S.pollead()*E.disc())%q
        counts.append(int(P.ellcard(E,q))**2)
    assert counts==[1296,3600,18496] and math.gcd(*counts)==16
    print('biquadratic transfer',counts,'gcd 16')

def pointlist(seed):
    setup(7 if seed==169 else seed)
    f=[(-3 if seed==169 else 1)*v for v in F]
    ff=P.Polrev(f)
    branches=[str(v) for v in P.nfroots(None,ff)]
    assert len(branches)==5
    xx=[Q(-1,10),Q(-2,23),Q(-1,13)] if s==12 else [Q(-1,6),Q(-1,7),Q(0)]
    vv={s+1/v if v else None for v in xx}
    assert vv==({2,-1,Q(1,2)} if s==12 else {0,1,None})
    pts=[(v,'0') for v in branches]
    for v in xx:
        r=P.subst(ff,x,P(str(v)))
        if seed==169:r/=(-3)
        y=P.sqrtint(r.numerator())/P.sqrtint(r.denominator())
        assert y**2==r and y
        for sign in (1,-1):
            h=sign*y*(t if seed==169 else 1)
            assert (h*h-P.subst(ff,x,P(str(v))))%(t*t-d)==0
            pts.append((str(v),str(h).replace('t','v')))
    assert len(set(pts))==11
    xs=[Q(a) for a,b in pts]
    return dict(f=f,affine_points=sorted(pts),total=12,height=max(max(abs(u.numerator),u.denominator) for u in xs),
                common_denominator=math.lcm(*(u.denominator for u in xs)))

def check(seed):
    places=locals_all(seed)
    basis();init17();rhs=rhs_data(places)
    test_branch(rhs);test_nonbranch(rhs)
    if seed==18:transfer18()
    for n in ([7,169] if seed==7 else [18]):print(n,pointlist(n))
if __name__=='__main__':
    for n in (list(map(int,sys.argv[1:])) or [7,18]):check(n)
