"""Exact arithmetic for a conditional Dem'janenko--Manin height frame.

This checker validates matrix inequalities. It does not prove that supplied maps,
height comparisons, or rank bounds describe the input curve. Its output always
retains those mathematical hypotheses explicitly.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd
import re


def q(value):
    if type(value) is int:
        return Fraction(value)
    if not isinstance(value, dict) or set(value) != {"n", "d"}:
        raise ValueError("Use an integer or a canonical rational object")
    n, d = value["n"], value["d"]
    if not isinstance(n, str) or not isinstance(d, str):
        raise ValueError("Rational numerator and denominator must be strings")
    if len(n)>1000 or len(d)>1000 or not re.fullmatch(r"0|-?[1-9][0-9]*",n) or not re.fullmatch(r"[1-9][0-9]*",d):
        raise ValueError("Noncanonical rational encoding")
    a,b=int(n),int(d)
    if gcd(a,b)!=1:
        raise ValueError("Rational must be in lowest terms")
    return Fraction(a,b)


def encoded(value):
    value=Fraction(value)
    return {"n":str(value.numerator),"d":str(value.denominator)}


def determinant(matrix):
    a=[list(map(Fraction,row)) for row in matrix]
    n=len(a);answer=Fraction(1)
    for i in range(n):
        pivot=next((j for j in range(i,n) if a[j][i]),None)
        if pivot is None:return Fraction(0)
        if pivot!=i:a[i],a[pivot]=a[pivot],a[i];answer=-answer
        p=a[i][i];answer*=p
        for j in range(i+1,n):
            ratio=a[j][i]/p
            for k in range(i+1,n):a[j][k]-=ratio*a[i][k]
    return answer


def principal_minors(matrix):
    n=len(matrix)
    for size in range(1,n+1):
        for subset in combinations(range(n),size):
            yield subset,determinant([[matrix[i][j] for j in subset] for i in subset])


def matrix(value,n,label,nonnegative=False):
    if not isinstance(value,list) or len(value)!=n or any(not isinstance(row,list) or len(row)!=n for row in value):
        raise ValueError(label+" has the wrong dimensions")
    a=[[q(x) for x in row] for row in value]
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(n)):
        raise ValueError(label+" must be symmetric")
    if nonnegative and any(x<0 for row in a for x in row):
        raise ValueError(label+" must have nonnegative entries")
    return a


def verify(packet):
    fields={"rank_upper","degree_matrix","sqrt_error_matrix","constant_error_matrix","eigenvalue_lower"}
    if not isinstance(packet,dict) or set(packet)!=fields:
        raise ValueError("Unexpected certificate fields")
    n=len(packet["degree_matrix"])
    if not 1<=n<=8:raise ValueError("This finite checker supports one through eight maps")
    r=packet["rank_upper"]
    if type(r) is not int or r<0:raise ValueError("Rank upper bound must be a nonnegative integer")
    D=matrix(packet["degree_matrix"],n,"degree matrix")
    A=matrix(packet["sqrt_error_matrix"],n,"square-root error",True)
    B=matrix(packet["constant_error_matrix"],n,"constant error",True)
    lam=q(packet["eigenvalue_lower"])
    if lam<=0:raise ValueError("Eigenvalue lower bound must be positive")
    shifted=[[D[i][j]-(lam if i==j else 0) for j in range(n)] for i in range(n)]
    minors=list(principal_minors(shifted))
    if any(value<0 for _,value in minors):
        raise ValueError("The claimed positive eigenvalue lower bound is false")
    a=max(map(sum,A));b=max(map(sum,B))
    result={"arithmetic_verified":True,"map_count":n,"rank_upper":r,
            "positive_eigenvalue_lower":encoded(lam),"sqrt_error_row_bound":encoded(a),
            "constant_error_row_bound":encoded(b),"principal_minors_checked":len(minors),
            "hypotheses_not_verified_by_this_checker":[
                "The supplied points lie in one canonical-height space of dimension at most rank_upper.",
                "Every relevant source point satisfies every stated height comparison.",
                "The source height is nonnegative, and exact bounded-height enumeration is available."
            ]}
    if n<=r:
        result.update(status="unresolved_rank_gap",height_upper=None)
        return result
    if not a:
        bound=b/lam
    else:
        # A dyadic rational above the positive quadratic root. The threshold
        # excludes the spurious root t=0 when b=0 and a>0.
        scale=1<<20
        upper=max(1,-(-(a+b).numerator*lam.denominator//((a+b).denominator*lam.numerator)))
        low,high=0,upper*scale
        while high-low>1:
            mid=(low+high)//2;t=Fraction(mid,scale)
            if 2*lam*t>=a and lam*t*t-a*t-b>=0:high=mid
            else:low=mid
        t=Fraction(high,scale)
        if 2*lam*t<a or lam*t*t-a*t-b<0:
            raise ValueError("Internal quadratic bound verification failed")
        result["sqrt_height_upper"]=encoded(t)
        bound=t*t
    result.update(status="conditional_height_bound",height_upper=encoded(bound))
    return result
