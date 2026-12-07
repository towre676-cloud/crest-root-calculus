"""Build exact lists in the original census coordinates. Requires cypari2/PARI.

The historical completions and the new path-exclusion theorem are inputs to
completeness. Independently verify source equations, twists, binary sextic
identities and all asserted images. Output is deterministic, in the power
basis of the field polynomial supplied by the census.
"""
import argparse
import gzip
import json
from fractions import Fraction
from math import gcd, lcm, prod
from pathlib import Path

from cypari2 import Pari

HERE = Path(__file__).resolve().parent
FD = HERE.parent
RECOVERED = FD.parent / "recovered" / "2026-12-07"
ARCHIVES = [
    "inert17-prime83-five-closures/inert17-final/five_completed_rows.json",
    "inert17-prime41-five-closures/inert17-twist/twist_five_completed_rows.json",
    "inert17-automated-reflection-six-closures/inert17-automated-reflection/six_completed_rows.json",
    "inert17-invariant-prime113-two-closures/two_completed_rows.json",
]
P = Pari()
T = P("v")
X = P("x")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def polynomial(coefficients, variable):
    return sum(P(str(a)) * variable**i for i, a in enumerate(coefficients))


def coeffs(value, degree):
    return tuple(str(P.lift(value).polcoef(i)) for i in range(degree))


def field_key(row):
    return row["seed"], tuple(row["field"])


def affine_row(row, candidates, expected, method, source):
    """Lift the bounded set of projective abscissae using exact fibre roots."""
    pol = polynomial(row["field"], T)
    K = P.nfinit(pol)
    degree = len(row["field"]) - 1
    f = polynomial(row["f"], X)
    points = set()
    for x in candidates:
        if x is None:
            continue
        u = P.Mod(x, pol)
        h = P.subst(f, X, u)
        for y in P.nfroots(K, X**2 - h):
            require(y*y == h, "incorrect ordinate")
            points.add((coeffs(u, degree), coeffs(y, degree)))
    require(None in candidates and int(P.poldegree(f)) == 5, "check infinity")
    require(len(points) + 1 == expected, f"unexpected count for seed {row['seed']}")
    den = lcm(*(Fraction(a).denominator for u, _ in points for a in u))
    return dict(seed=row["seed"], field=row["field"], quadratic_target=row["quadratic_target"],
                f=row["f"], method=method, source=source, total=expected, points_at_infinity=1,
                common_x_denominator=den, affine_points=[dict(x=x, y=y) for x,y in sorted(points)])


def load_archives(census):
    rows = {}
    for archive in ARCHIVES:
        for r in json.loads((RECOVERED/archive).read_text())["rows"]:
            k = r["seed"], tuple(r["field_polynomial_ascending"])
            original = census[k]
            require(k not in rows and original["status"] == "open", "overlapping archive")
            require(original["f"] == r["coefficients_ascending"] and
                    original["quadratic_target"] == r["source_target"], "source identity")
            pol = polynomial(k[1], T)
            f = polynomial(original["f"], X)
            pts = set()
            for point in r["affine_points"]:
                x, y = (P.Mod(polynomial(point[i], T), pol) for i in ("x","y"))
                require(y*y == P.subst(f, X, x), "archive point off curve")
                pts.add((str(x),str(y)))
            require(r["points_at_infinity"] == 1 and len(pts)+1 == r["total_projective"], "count")
            rows[k] = r
    require(len(rows) == 18, "expected passes IV–VII")
    return rows


def paired_shape(row, archive, census):
    # Pass V already proved a complete list over this SAME field for the
    # opposite s=3 twist. In the quintic x charts use a projective fractional-linear pullback.
    key = field_key(row)
    partner = {9:114, 127:46, 165:436}[row["seed"]], key[1]
    src = archive[partner]
    f = polynomial(row["f"], X)
    g = polynomial(census[partner]["f"], X)
    # Going from the old s=3 chart x to the new s=5 chart:
    # v3=3+1/x, v5=(v3+1)/(2v3-1), x5=1/(v5-5).
    num, den = 5*X+2, -21*X-9
    # Homogenize to degree six (the sixth branch point is infinity).
    pulled = sum(a * num**i * den**(6-i) for i,a in enumerate(row["f"]))
    ratio = P.simplify(pulled/g)
    require(P.poldegree(ratio) == 0 and ratio*g == pulled and 5*(-9)-2*(-21) != 0,
            "projective map failed")
    pol = polynomial(row["field"], T)
    require(len(P.nfroots(P.nfinit(pol), X**2-ratio)) == 2, "twist is not a square")
    # Infinity maps to -5/21. At the unique pole the image is infinity.
    numbers = {str(P(-5)/21)}
    for pt in src["affine_points"]:
        a = P.Mod(polynomial(pt["x"], T), pol)
        b = -21*a-9
        numbers.add(str(P.lift((5*a+2)/b)) if b else None)
    points = {P(n) if n is not None else None for n in numbers}
    return affine_row(row, points, src["total_projective"], "binary sextic isomorphism",
                      dict(source_seed=partner[0], source_field=list(key[1]),
                           source_to_target_x="(5*x+2)/(-21*x-9)", sextic_factor=str(ratio)))


# A row belongs here only after every residual path is excluded and both
# rational twists needed by the preceding descent have complete answers.
LOCAL_PRIMES = {
    (13,-1,-1):73, (13,-3,-1):61, (13,13,-13):61,
    (13,3,-3):157, (15,13,-13):211, (18,7,2):53,
}


RANK_TARGETS={(13,-7,-10):6, (15,5,1):12, (16,2,1):12}


def normalized_transfer(row, target):
    key=tuple(row["quadratic_target"])
    s, d, c = key
    f = row["f"]
    scale = Fraction(f[0], (s*(s-1))**2)
    base = 1
    forms = [(1,-s),(1,s-1),(s,-1),(s-1,-s),(s-1,1),(s,1-s)]
    for a,b in forms:
        base *= a + (a*s+b)*X
    require(P(str(scale))*base == polynomial(f,X), "source chart")
    pol = polynomial(row["field"],T)
    K = P.nfinit(pol)
    require(len(P.nfroots(K, X**2-d))==2 and len(P.nfroots(K, X**2-P(str(scale/c))))==2,
            "subfield or twist scalar")
    if len(row["field"])==5:
        # The two nontrivial relative characters of the normalized elliptic
        # quotient are checked over Q, before changing the twist over L.
        subfields = {int(P.core(P.nfdisc(v[0]))) for v in P.nfsubfields(pol,2)}
        require(d in subfields and len(subfields)==3,"quartic character group")
        def curve(k):
            roots=[k*r for r in ((s*(s-1))**3,s**3,-(s-1)**3)]
            cubic=prod(X-e for e in roots)
            return P.ellinit([0,cubic.polcoef(2),0,cubic.polcoef(1),cubic.polcoef(0)])
        for char in subfields-{d}:
            require(P.ellrank(curve(int(P.core(c*char))))[1]==0,"rank transfer")
        E=curve(c)
        orders=[]
        for q,order in row["reductions"]:
            require(P.isprime(q) and q>2 and len(P.polrootsmod(pol,q))==4 and
                    int(P.poldisc(polynomial(f,X))*f[-1]*E.disc())%q, "bad transfer prime")
            require(int(P.ellcard(E,q))**2==order,"wrong Jacobian order")
            orders.append(order)
        require(gcd(*orders)==16,"torsion")
    xs = {P(x) for x in target["finite_x"]} | {None}
    if key == (16,-1,-1):
        require(row["field"] == [1,0,1] and not target["missing_twists"], "Gaussian dependencies")
        return affine_row(row,xs,18,"four-form torsion traces",
                          dict(normalized_scale=c,source_scale=str(scale),
                               proof="GAUSSIAN-16.md"))
    if key in RANK_TARGETS:
        return affine_row(row,xs,RANK_TARGETS[key],"central values and four-form descent",
                          dict(normalized_scale=c,source_scale=str(scale)))
    expected = 6 if s==18 else 18 if d==-1 else 12
    witness = dict(normalized_scale=c, source_scale=str(scale), auxiliary_prime=LOCAL_PRIMES[key])
    if key == (13,3,-3):
        witness.update(auxiliary_field=[-3,0,1], sqrt_d_mod_prime=72,
                       residue_degree_over_Q_in_source=2)
    return affine_row(row,xs,expected,"local squareclass exclusion",witness)


def build():
    census = {field_key(r):r for r in json.loads(gzip.decompress((FD/"census.json.gz").read_bytes()))}
    archive = load_archives(census)
    # Finite abscissae from the preceding cover stage. The separate local
    # verifier also reconstructs this exact upper bound after closing the
    # outstanding paths. It regenerates the S-unit basis and never reuses
    # archived numerical path indices.
    with gzip.open(FD/"quadratic"/"targets.json.gz") as stream:
        targets={tuple(r["key"]):r for r in json.load(stream)}
    local_receipts = {tuple(r["key"]):r for r in json.loads((HERE/"auxiliary_witnesses.json").read_text())}
    require(local_receipts.keys()==LOCAL_PRIMES.keys(),"local certificate targets")
    for key,r in local_receipts.items():
        require(r["remaining"]==0 and not r["missing_rational_twists"] and
                targets[key]["finite_x"]==r["finite_x"] and r["initial"]==len(r["unresolved_masks"]),
                "incomplete local proof")
        for place in r["places"]:
            allowed = set(map(tuple, place["allowed"]))
            projected = set(map(tuple, place["projected"]))
            require(len(place["projected"])==r["initial"] and not allowed.intersection(projected),
                    "surviving local class")
    new = []
    for k,r in census.items():
        if r.get("quadratic_target") == [5,2,1]:
            new.append(paired_shape(r,archive,census))
        elif r.get("quadratic_target")==[14,13,3]:
            target=targets[14,13,3]
            require(target["missing_twists"]==[39] and not target["unresolved"] and
                    r["seed"]==2 and r["field"]==[-13,0,1], "seed 2 dependency")
            xs={P(x) for x in target["finite_x"]} | {None}
            new.append(affine_row(r,xs,6,"four-form rank-zero quotient",
                                  dict(twist=39,elliptic_roots=[0,74115,3404715])))
        elif (key:=tuple(r.get("quadratic_target",[]))) in (LOCAL_PRIMES.keys()|RANK_TARGETS.keys()|{(16,-1,-1)}):
            new.append(normalized_transfer(r, targets[key]))
    new.sort(key=field_key)
    require(all(census[field_key(r)]["status"]=="open" and field_key(r) not in archive for r in new),
            "previously completed row")
    done = set(archive) | {field_key(r) for r in new} | {k for k,r in census.items() if r["status"]=="complete"}
    remaining = [r for k,r in census.items() if k not in done and len(r.get("active_characters",[]))==2]
    return dict(baseline_complete=sum(r["status"]=="complete" for r in census.values()),
                historical_additions=len(archive), new_rows=new, complete=len(done),
                total=len(census), open=len(census)-len(done), two_character_open=len(remaining),
                remaining_two_character_targets=sorted({tuple(r["quadratic_target"]) for r in remaining}))


def export_census(data):
    """Export all statuses and certified lists in a single power-basis format."""
    source=json.loads(gzip.decompress((FD/"census.json.gz").read_bytes()))
    extensions={field_key(r):r for r in data["new_rows"]}
    for archive in ARCHIVES:
        for r in json.loads((RECOVERED/archive).read_text())["rows"]:
            k=r["seed"],tuple(r["field_polynomial_ascending"])
            extensions[k]=dict(total=r["total_projective"],affine_points=r["affine_points"],method=archive)
    rows=[]
    for r in source:
        out=dict(seed=r["seed"],field=r["field"],f=r["f"],status=r["status"])
        for name in ("active_characters","quadratic_target"):
            if name in r:
                out[name]=r[name]
        k=field_key(r)
        if k in extensions:
            new=extensions[k]
            out.update(status="complete",total=new["total"],affine_points=new["affine_points"],
                       method=new["method"],points_at_infinity=1)
        elif r["status"]=="complete":
            degree=len(r["field"])-1
            pol=polynomial(r["field"],T)
            pts=[dict(x=coeffs(P.Mod(P(x),pol),degree), y=coeffs(P.Mod(P(y),pol),degree))
                 for x,y in r["affine_points"]]
            require(len(pts)+1==r["total"],"baseline count")
            out.update(total=r["total"],affine_points=pts,method=r.get("method","original census"),
                       points_at_infinity=1)
        if out["status"]=="complete":
            pol=polynomial(out["field"],T)
            f=polynomial(out["f"],X)
            seen=set()
            for point in out["affine_points"]:
                x,y=(P.Mod(polynomial(point[coord],T),pol) for coord in ("x","y"))
                require(y*y==P.subst(f,X,x),"combined census point off curve")
                seen.add((str(x),str(y)))
            require(len(seen)+1==out["total"] and f.poldegree()==5,"combined census count")
        rows.append(out)
    require(sum(r["status"]=="complete" for r in rows)==data["complete"],"export status mismatch")
    return (json.dumps(rows,separators=(",",":"))+"\n").encode()


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="replace the exact coordinate receipt")
    parser.add_argument("--export-census",type=Path,help="write all 1,248 rows with current statuses and coordinates")
    args=parser.parse_args()
    data=build()
    receipt=HERE/"source_lists.json"
    output=json.dumps(data,indent=2)+"\n"
    if args.write:
        receipt.write_text(output)
    else:
        require(receipt.read_text()==output,"source receipt differs")
    current = export_census(data)
    combined = HERE/"current_census.json.gz"
    if args.write:
        combined.write_bytes(gzip.compress(current,mtime=0))
    else:
        require(gzip.decompress(combined.read_bytes())==current,"combined current census differs")
    if args.export_census:
        args.export_census.write_bytes(current)
    for r in data["new_rows"]:
        print(r["seed"],r["field"],r["total"],r["common_x_denominator"])
    print("complete",data["complete"],"/",data["total"],"two-character open",data["two_character_open"])
