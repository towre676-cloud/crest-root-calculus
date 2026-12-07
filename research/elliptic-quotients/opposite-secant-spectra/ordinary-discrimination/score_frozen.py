"""Replay the fixed-panel holdout and verify its neighbour and cohort certificates."""
import argparse
from collections import Counter
from hashlib import sha1
from itertools import product
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = Path("research/recovered/2026-12-07/towre676-cloud-research-audit/quotient-panel")
PINNED = "28460b9069e1c2c0391a8b3a863982a5a38b57e1"
PANEL = (77,269,341,392,444,540)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def gram(parent):
    d,a,b,c,u,v,w = parent
    return ((a,u,v),(u,b,w),(v,w,c))


def det(g):
    (a,b,c),(d,e,f),(h,i,j) = g
    return a*(e*j-f*i) - b*(d*j-f*h) + c*(d*i-e*h)


def inner(g, x, y):
    return sum(x[i]*g[i][j]*y[j] for i in range(3) for j in range(3))


def transform(g, b):
    cols = list(zip(*b))
    return [[inner(g,x,y) for y in cols] for x in cols]


def projective(x):
    first = next(t%3 for t in x if t%3)
    return tuple(t*first%3 for t in x)


def bad_primes(d):
    p = 2
    while p*p <= d:
        if d%p == 0:
            yield p
            while d%p == 0:
                d //= p
        p += 1
    if d > 1:
        yield d


def audit_isometry(row):
    g, edges = gram(row["parent"]), row["secants"]
    d = det(g)
    check(d == row["parent"][0] and d%3 == 1, "parent determinant")
    check(g[0][0] > 0 and g[0][0]*g[1][1]>g[0][1]**2 and d>0, "positive definite")
    check(all(inner(g,x,x)%4 in {0,1} for x in product(range(2),repeat=3)), "norm mod four")
    check(any(inner(g,x,x)%8==1 for x in product(range(4),repeat=3)), "dyadic unit")
    for p in bad_primes(d):
        if p==2:
            continue
        rank_at_least_two = any((g[i][k]*g[j][l]-g[i][l]*g[j][k])%p
                                for i in range(3) for j in range(i)
                                for k in range(3) for l in range(k))
        check(rank_at_least_two or any(pow(g[i][i],(p-1)//2,p)==1 for i in range(3)),
              "odd-prime unit")
    points = [projective(p) for edge in edges for p in edge]
    conic = {projective(x) for x in product(range(3),repeat=3)
             if any(x) and inner(g,x,x)%3==0}
    check(len(points)==len(set(points))==4 and set(points)==conic, "opposite secants")
    neighbours = []
    for point,b in zip(points,row["scaled_neighbour_bases"],strict=True):
        check(abs(det(b))==27, "scaled neighbour determinant")
        for x in zip(*b):
            if any(t%3 for t in x):
                check(projective(x)==point and inner(g,x,x)%9==0, "fractional neighbour column")
            else:
                check(inner(g,x,point)%9==0, "integral neighbour column")
        scaled = transform(g,b)
        check(all(t%9==0 for r in scaled for t in r), "integral neighbour Gram matrix")
        neighbours.append([[t//9 for t in r] for r in scaled])
    partners = row["right_partners"]
    check(sorted(partners)==[0,1], "neighbour permutation")
    for i,(j,m) in enumerate(zip(partners,row["left_to_right"],strict=True)):
        check(abs(det(m))==1 and transform(neighbours[2+j],m)==neighbours[i], "neighbour isometry")


def sides(secants):
    return tuple(tuple(sorted(projective(p) for p in edge)) for edge in secants)


def audit_alignment(old, rows, alignment):
    source = {r.get("t",0):r for r in old if r["category"]=="neighbour_isometry"}
    check(set(source)=={0,1,2,4,5,6,7}, "archived parameters")
    by_row = {}
    for certificate in alignment:
        t = certificate["t"]
        i = certificate["neighbour_row"]
        x, y = source.pop(t), rows[i-1]
        m = certificate["parent_transform"]
        check(i not in by_row and 1<=i<=len(rows) and abs(det(m))==1, "family identifier")
        check(transform(gram(y["parent"]),m)==[list(r) for r in gram(x["parent"])], "parent isometry")
        image = [[tuple(sum(a*b for a,b in zip(r,p)) for r in m) for p in edge] for edge in x["secants"]]
        target = sides(y["secants"])
        if certificate["reverse_sides"]:
            target = target[::-1]
        check(sides(image)==target, "transported secants")
        by_row[i] = (x,certificate["reverse_sides"])
    check(not source, "unmatched archived family")
    return by_row


def summarize(rows):
    hits = [[a!=b for a,b in r["panel_counts"]] for r in rows]
    return {"pairs":len(rows), "separated":sum(any(h) for h in hits),
            "missed":sum(not any(h) for h in hits),
            "per_norm":[sum(col) for col in zip(*hits)],
            "hit_multiplicities":dict(sorted(Counter(str(sum(h)) for h in hits).items())),
            "max_first_difference":max(r["first_difference"] for r in rows)}


def score(root, neighbour_receipt):
    if not __debug__:
        raise RuntimeError("The archived replay requires enabled Python assertions")
    sys.path.insert(0,str(root / ARCHIVE))
    from replay import two_counts, upstream_json
    raw = (root/ARCHIVE/"family-receipt.json").read_bytes()
    digest = sha1(b"blob "+str(len(raw)).encode("ascii")+b"\0"+raw).hexdigest()
    check(digest=="62f72038d68cb189e25e99d5c300ce99560ed651", "frozen archive Git blob")
    frozen = json.loads(raw)
    check(tuple(frozen["expanded_panel"])==PANEL, "frozen panel")
    old = frozen["pairs"]
    original = upstream_json("local-square.json")
    aggregate = upstream_json("census-200000.json")
    new = json.loads(neighbour_receipt.read_text())
    centres = new["pairs"]
    check(new["child_determinant_interval_open_closed"]==[0,200000], "census interval")
    family = audit_alignment(old,centres,new["family_alignment"])
    used = set()
    rows, fingerprints = [],set()
    bands, neighbor_bands = Counter(),Counter()
    def add(identifier, category, parent, edges, archived=None, reverse=False):
        left,right = two_counts(parent,edges)
        d = 9*parent[0]
        check(0 < d <= 200000 and left[1]==right[1]==0, "child realization and bounds")
        check(all(left[n*n]==right[n*n] for n in range(1,isqrt(len(left)-1)+1)), "square counts")
        key = (d,tuple(sorted((tuple(left),tuple(right)))))
        check(key not in fingerprints, "repeated pair up to isometry and exchange")
        fingerprints.add(key)
        cnt = [[left[n],right[n]] for n in PANEL]
        if archived is not None:
            check(archived["source"] not in used, "archived row reused")
            used.add(archived["source"])
            expected = [r[::-1] for r in cnt] if reverse else cnt
            check(archived["expanded_panel_counts"]==expected,"archived coefficients")
        n = next(i for i,(a,b) in enumerate(zip(left,right,strict=True)) if a!=b)
        rows.append({"id":identifier, "cohort":"training" if archived else "holdout",
                     "category":category, "child_determinant":d, "panel_counts":cnt,
                     "first_difference":n, "first_counts":[left[n],right[n]]})
        bands[d//10000*10000] += 1
        if category=="neighbour_isometry":
            neighbor_bands[d//10000*10000] += 1
    for i,r in enumerate(original,1):
        archived = old[i-1]
        check(r["parent"]==archived["parent"] and r["edges"]==archived["secants"], "local row")
        category = "local" if "local_obstructions" in r else "residual"
        check(category==archived["category"], "archived mechanism")
        add(f"local-square-{i:03}",category,r["parent"],r["edges"],archived)
    for i,r in enumerate(centres,1):
        audit_isometry(r)
        archived, reverse = family.get(i,(None,False))
        add(f"neighbour-{i:03}","neighbour_isometry",r["parent"],r["secants"],archived,reverse)
    check(len(used)==len(old)==128 and len(rows)==280,"complete cohort partition")
    for lo,band in aggregate["determinant_bands"].items():
        check(bands[int(lo)]==band.get("jacobian_square_isospectral",0),"aggregate band")
        check(neighbor_bands[int(lo)]==band.get("neighbour_isometry",0),"mechanism band")
    return {"source_commit":PINNED, "ordinary_norm_cap":600, "frozen_panel":PANEL,
            "training":summarize([r for r in rows if r["cohort"]=="training"]),
            "holdout":summarize([r for r in rows if r["cohort"]=="holdout"]),
            "combined":summarize(rows), "pairs":rows}


def write_rows(path,data):
    metadata = {k:v for k,v in data.items() if k!="pairs"}
    header = json.dumps(metadata,indent=2)[:-2]
    rows = ",\n".join("    "+json.dumps(r,separators=(",",":")) for r in data["pairs"])
    path.write_text(header+',\n  "pairs": [\n'+rows+"\n  ]\n}\n",encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    repo = next((d for d in HERE.parents if (d/ARCHIVE).is_dir()), None)
    parser.add_argument("--repo",type=Path,default=repo)
    parser.add_argument("--certificates",type=Path,default=HERE/"neighbour-certificates.json")
    parser.add_argument("--output",type=Path)
    opts=parser.parse_args()
    if opts.repo is None:
        parser.error("supply the repository root")
    result=score(opts.repo.resolve(),opts.certificates)
    if opts.output:
        write_rows(opts.output,result)
    else:
        check(json.loads((HERE/"frozen-validation.json").read_text())==
              json.loads(json.dumps(result)), "frozen holdout receipt")
    print(json.dumps({k:v for k,v in result.items() if k!="pairs"},indent=2))
