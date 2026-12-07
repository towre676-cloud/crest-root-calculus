"""Check the neighbour certificates and compare exact identifiers with consecutive band receipts."""
import argparse
import json
from pathlib import Path

from adaptive import child_inputs, histogram
from score_frozen import HERE, PANEL, audit_isometry, check


def identifier(row, key):
    return tuple(row["parent"]), tuple(tuple(tuple(p) for p in e) for e in row[key])


def compare(certificates, bands):
    certificate = json.loads(certificates.read_text())
    low, high = certificate["child_determinant_interval_open_closed"]
    records = certificate["pairs"]
    lookup = {}
    for row in records:
        audit_isometry(row)
        key = identifier(row,"secants")
        check(key not in lookup, "duplicate neighbour certificate")
        check(low < 9*key[0][0] <= high, "certificate outside its interval")
        lookup[key] = row
    check(len(lookup)==certificate["neighbour_isometry_pairs"],"incorrect certificate total")

    results = []
    last = low
    for band in sorted((json.loads(f.read_text()) for f in bands),key=lambda b:b["lower_exclusive"]):
        lower,upper = band["lower_exclusive"],band["upper_inclusive"]
        check(lower==last and lower<upper<=high,"bands must give an adjacent partition of the interval")
        check(tuple(band["frozen_panel"])==PANEL,"band uses a different frozen panel")
        seen = set()
        for row in band["pairs"]:
            if row["proof"]!="neighbour_isometry":
                continue
            key = identifier(row,"edges")
            check(key in lookup and key not in seen,"band and certificate identifiers differ")
            check(lower < row["D"] == 9*key[0][0] <= upper,"band determinant")
            seen.add(key)
            _,_,children = child_inputs(row["parent"],row["edges"])
            cap = max(*PANEL,row["first"])
            a,b = (histogram(g,cap) for g in children)
            check(a[1]==b[1]==0,"non-Jacobian child represents 1")
            n = next((i for i in range(1,cap+1) if a[i]!=b[i]),None)
            check(n==row["first"] and [a[n],b[n]]==row["first_counts"],"first witness")
            check([[a[i],b[i]] for i in PANEL]==row["panel_counts"],"frozen-panel counts")
        expected = {k for k in lookup if lower<9*k[0][0]<=upper}
        check(seen==expected and len(seen)==band["counts"].get("neighbour_isometry",0),
              "incomplete neighbour stratum")
        results.append((lower,upper,len(seen)))
        last = upper
    check(last==high,"band partition stops early")
    return results


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bands",nargs="+",type=Path)
    parser.add_argument("--certificates",type=Path,default=HERE/"neighbour-200000-300000.json")
    args=parser.parse_args()
    for low,high,n in compare(args.certificates,args.bands):
        print(f"{low} < D <= {high}: {n} matched pairs")
