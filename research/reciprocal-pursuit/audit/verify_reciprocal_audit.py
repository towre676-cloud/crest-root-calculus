"""Independent boundary and constant checks for the pinned reciprocal package.

Requires SymPy for the original finite replay and the chart witnesses. Every
logarithm comparison below uses rational series bounds, not floating point.
"""
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import sympy as s

ROOT = Path(__file__).resolve().parents[1]
UP = ROOT / "upstream"


def require(test, message):
    if not test:
        raise ValueError(message)


def log_ratio(a, b, terms=48):
    """Positive rational enclosure for log(a/b), a>b>0."""
    z = Q(a-b, a+b)
    require(0 < z < 1, "log series requires a>b>0")
    lower = 2*sum((z**(2*k+1)/Q(2*k+1) for k in range(terms)), Q(0))
    tail = 2*z**(2*terms+1)/(Q(2*terms+1)*(1-z*z))
    return lower, lower+tail


def main():
    provenance = json.loads((UP / "provenance.json").read_text())
    for record in provenance["files"]:
        data=(UP / record["path"]).read_bytes()
        require(hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()==record["git_blob_sha"], "pinned Git blob mismatch")
        require(hashlib.sha256(data).hexdigest()==record["sha256"], "source SHA256 mismatch")
    # A new interpreter with environment flags ignored keeps upstream asserts active.
    replay=subprocess.run([sys.executable,"-B","-E",str(UP/"replay.py")],cwd=UP,text=True,capture_output=True,check=True)
    require(replay.stdout==(UP/"replay-output.txt").read_text(),"replay differs from pinned record")
    require(not replay.stderr,"upstream replay emitted unexpected stderr")

    l2,u2=log_ratio(2,1)
    l3,u3=log_ratio(3,1)
    l118,u118=log_ratio(11,8)
    l87,u87=log_ratio(8,7)
    # 132=2^5*3*(11/8), 36=2^2*3^2, 7=2^3/(8/7).
    c_low=(5*l2+l3+l118)/3
    c_high=(5*u2+u3+u118)/3
    d_low=2*l2+2*l3
    d_high=2*u2+2*u3
    require(Q(69,100)<l2 and u2<Q(7,10),"generator logarithm enclosure")
    require(c_high<Q(5,3),"canonical height constant")
    require(3*l2-u87>Q(28,15),"small rational height search ceiling")
    require(c_high+1<4*l2,"Northcott coefficient ceiling 2 exp(c+1)<32")
    require((c_high+d_high)/4<Q(1304,1000),"diagonal height ceiling")
    uniform_square=(4*c_high*c_high+(d_high+c_high)**2)/16
    require(uniform_square<Q(1537,1000)**2,"uniform rank-one bound below1.537")
    # The original rational proof uses these strict inequalities.
    require((240*Q(69,100)-Q(5,3))/512>Q(5,16),"primitive generator lower bound")
    require((241*Q(7,10)+Q(5,3))/512<Q(2,5),"primitive generator upper bound")

    # Nonconstant restriction witnesses, avoiding an inference based only on
    # the degree of the plane curves and generic birationality.
    X,Y,Z=s.symbols("X Y Z")
    ts=[(Y-Z)*(X*Y+X*Z-Z*Z),X*Z*Z+Y*Z*Z-X*X*Y-Z**3,
        X*(Z*Z-Y*Y-X*Z),Z*(Y*Z-X*Z+X*X-Y*Y)]
    def tau(a,b,c):
        t=[s.expand(f.subs({X:a,Y:b,Z:c})) for f in ts]
        return [s.simplify(-s.prod(t[k] for k in range(4) if k!=j)*sum(t)) for j in range(4)]+[s.prod(t)]
    def coordinate_point(v,index):
        return v[index]!=0 and all(v[j]==0 for j in range(5) if j!=index)
    require(coordinate_point(tau(0,s.I,1),2),"sextic cusp point")
    require(coordinate_point(tau(-1,0,1),4),"second sextic image")
    require(coordinate_point(tau(0,-1,1),2),"quintic cusp point")
    require(coordinate_point(tau(1,-1,1),1),"second quintic image")

    report={
        "schema_version":1,
        "source_commit":provenance["commit"],
        "status":"passed_with_standard_mathematical_inputs",
        "pinned_source_files":len(provenance["files"]),
        "upstream_replay_matches_exactly":True,
        "rank_twists":{"1":0,"-1":0,"2":0,"-2":1},
        "sieve_counts":[7488,102,6,4],
        "affine_points":16,"projective_points":18,
        "rational_log_bounds":"48-term positive atanh series with an explicit rational tail",
        "rank_one_uniform_height_strict_upper":{"numerator":1537,"denominator":1000},
        "moduli_nonconstant_witnesses":{
            "sextic":[{"source":"[0:i:1]","image":"e2"},{"source":"[-1:0:1]","image":"e4"}],
            "quintic":[{"source":"[0:-1:1]","image":"e2"},{"source":"[1:-1:1]","image":"e1"}]},
        "scope":["standard Mordell-Weil, Neron-Tate and rational2-isogeny descent theorems are used",
                 "the restricted rank-one theorem and exact field count are supported",
                 "bounded total degree or bounded depth is essential to the finite-isogeny-graph claim",
                 "unconditional arbitrary-curve termination is not established"],
        "universal_termination_claim":False}
    (ROOT/"audit/audit-results.json").write_text(json.dumps(report,indent=2)+"\n")
    (ROOT/"audit/replayed-output.txt").write_text(replay.stdout)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
