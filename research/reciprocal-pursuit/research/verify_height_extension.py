"""Replay exact identities, rational ceilings, and height-frame controls."""
from copy import deepcopy
from decimal import Decimal,localcontext
from fractions import Fraction as F
import json
from pathlib import Path
import sympy as s

from height_frame import determinant,encoded,principal_minors,verify

HERE=Path(__file__).resolve().parent


def log_interval(x,terms=48):
    x=F(x)
    if x<=1:raise ValueError("This positive-series helper requires x>1")
    z=(x-1)/(x+1)
    low=2*sum((z**(2*j+1)/F(2*j+1) for j in range(terms)),F())
    tail=2*z**(2*terms+1)/(F(2*terms+1)*(1-z*z))
    return low,low+tail


def exp_upper(x,terms=48):
    x=F(x);term=F(1);total=F(1)
    for j in range(1,terms+1):term*=x/j;total+=term
    following=term*x/(terms+1)
    ratio=x/(terms+2)
    if not 0<=ratio<1:raise ValueError("Exponential tail ratio invalid")
    return total+following/(1-ratio)


def main():
    checks={}
    l2,u2=log_interval(2);l3,u3=log_interval(3);l118,u118=log_interval(F(11,8))
    c_hi=(5*u2+u3+u118)/3;d_hi=2*u2+2*u3
    checks["log_bounds"]=c_hi<F(407,250) and d_hi<F(448,125)
    b1_squared=(4*c_hi*c_hi+(c_hi+d_hi)**2)/16
    checks["rank_one_strict_ceiling"]=b1_squared<F(1537,1000)**2
    checks["rank_one_multiplicative_ceiling"]=exp_upper(F(1537,1000))<F(14,3)
    cm_first_squared=c_hi*c_hi/4+(c_hi+d_hi)**2/12
    sqrt3_low=F(433,250)
    cm_second_hi=((3-sqrt3_low)*c_hi+d_hi)/(2*sqrt3_low)
    checks["sqrt_three_lower"]=sqrt3_low*sqrt3_low<3
    checks["cm_rank_two_strict_ceiling"]=cm_first_squared<F(1711,1000)**2 and cm_second_hi<F(1711,1000)
    checks["cm_multiplicative_ceiling"]=exp_upper(F(1711,1000))<F(28,5)
    x=s.symbols('x');zeta=(-1+s.I*s.sqrt(3))/2
    transformed=[]
    for k in range(3):
        for sign in (1,-1):
            u2=zeta**k/x**2
            addition=(x**6-1)*(1-sign*s.I/x**3)**2/(x**2-u2)**2-x**2-u2
            xx=zeta**(2*k)*x
            R=(-sign*2*s.I*xx**3-3*xx**2+sign*2*s.I*xx)/((xx**2-1)*(xx-sign*s.I)**2)
            difference=s.cancel(addition-zeta**(2*k)*R,extension=[s.I,s.sqrt(3)])
            transformed.append(difference==0)
    checks["six_addition_map_identities"]=all(transformed)
    checks["three_isogeny_identity"]=s.expand((x**3-1)*(x**3+8)**2-(x**3-4)**3-27*x**6)==0
    half={"n":"1","d":"2"}
    frame={"rank_upper":2,"degree_matrix":[[1,0,0],[0,1,0],[0,0,1]],
           "sqrt_error_matrix":[[0,0,0],[0,0,0],[0,0,0]],
           "constant_error_matrix":[[0,half,half],[half,0,half],[half,half,0]],
           "eigenvalue_lower":1}
    sharp=verify(frame)
    G=[[F(1) if i==j else F(-1,2) for j in range(3)] for i in range(3)]
    checks["sharp_rank_two_frame"]=sharp["height_upper"]==encoded(1) and determinant(G)==0 and determinant([row[:2] for row in G[:2]])>0 and all(v>=0 for _,v in principal_minors(G))
    no_gap=deepcopy(frame);no_gap["rank_upper"]=3
    checks["missing_rank_gap_stays_open"]=verify(no_gap)["status"]=="unresolved_rank_gap"
    bad=deepcopy(frame);bad["eigenvalue_lower"]=2
    try:verify(bad);checks["false_eigenvalue_rejected"]=False
    except ValueError:checks["false_eigenvalue_rejected"]=True
    bad=deepcopy(frame);bad["rank_upper"]=True
    try:verify(bad);checks["boolean_rank_rejected"]=False
    except ValueError:checks["boolean_rank_rejected"]=True
    bad=deepcopy(frame);bad["constant_error_matrix"][0][0]=0.1
    try:verify(bad);checks["floating_error_rejected"]=False
    except ValueError:checks["floating_error_rejected"]=True
    square_root_example=deepcopy(frame)
    square_root_example["sqrt_error_matrix"]=[[1,0,0],[0,1,0],[0,0,1]]
    sqrt_result=verify(square_root_example)
    ceiling=F(sqrt_result["sqrt_height_upper"]["n"])/F(sqrt_result["sqrt_height_upper"]["d"])
    checks["square_root_error_bound"]=ceiling**2-ceiling-1>=0
    ss,tt,kk=s.symbols('s t k')
    a=(ss-kk*tt,tt+kk*ss);b=(ss+kk*tt,tt-kk*ss)
    checks["equal_height_escape_identity"]=s.expand(sum(v*v for v in a)-sum(v*v for v in b))==0
    M=17*41*73
    escape_checks=[]
    for n in (1,10,1000000):
        av=(M*n,0);bv=(0,M*n)
        escape_checks.append(sum(v*v for v in av)==sum(v*v for v in bv)
                             and sum(a*b for a,b in zip(av,bv))==0
                             and av[0]*bv[1]-av[1]*bv[0]>0
                             and all(v%p==0 for p in (17,41,73) for v in (*av,*bv)))
    checks["finite_congruence_escape_family"]=all(escape_checks)
    if not all(checks.values()):raise RuntimeError("Failed checks: "+str([k for k,v in checks.items() if not v]))
    with localcontext() as ctx:
        ctx.prec=50;c=Decimal(132).ln()/3;d=Decimal(36).ln();root3=Decimal(3).sqrt()
        B1=(4*c*c+(c+d)**2).sqrt()/4
        BCM=max((c*c/4+(c+d)**2/12).sqrt(),((3-root3)*c+d)/(2*root3))
        display={"rank_one_log_height":str(B1),"rank_one_multiplicative_height":str(B1.exp()),
                 "cm_rank_two_log_height":str(BCM),"cm_rank_two_multiplicative_height":str(BCM.exp())}
    result={"schema_version":1,"checks":checks,"checks_passed":len(checks),
            "all_checks_passed":True,"strict_rational_log_height_ceilings":{"rank_one":encoded(F(1537,1000)),"cm_rank_two":encoded(F(1711,1000))},
            "strict_rational_multiplicative_ceilings":{"rank_one":encoded(F(14,3)),"cm_rank_two":encoded(F(28,5))},
            "illustrative_decimal_values":display,"sharp_rank_two_frame":sharp,
            "square_root_error_frame":sqrt_result,
            "proof_dependencies":["Audited log132/3 elliptic height comparison.","Audited log36 lower bound for both degree-four addition maps.","For the Q(zeta24) application, the separately audited rank-one result over Q(zeta8)."],
            "new_Q_zeta24_point_count_claim":False,"universal_termination_claim":False}
    (HERE/'height-extension-results.json').write_text(json.dumps(result,indent=2)+'\n')
    (HERE/'height-frame-example.json').write_text(json.dumps(frame,indent=2)+'\n')
    print(json.dumps({"checks_passed":len(checks),"rank_one_height":display["rank_one_log_height"],"cm_rank_two_height":display["cm_rank_two_log_height"]}))


if __name__=='__main__':main()
