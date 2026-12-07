"""Build or verify adaptive witnesses and recalibrated determinant-specific panels."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from statistics import median

from adaptive import child_inputs, compare_from_counts, discriminate, histogram


CATALOG_CAP = 600


def smallest_panel(differences):
    """Minimum cardinality, then lexicographically least, over indices 1..600."""
    # Equal incidence columns are interchangeable; retain the smallest norm.
    columns = {}
    goal = (1 << len(differences)) - 1
    for n in range(1, CATALOG_CAP+1):
        mask = sum(1 << i for i, row in enumerate(differences) if n in row)
        if mask:
            columns.setdefault(mask, n)
    # Each state records the best panel with exactly its current union.
    best = {0: ()}
    for mask, n in columns.items():
        for covered, panel in list(best.items()):
            candidate = (*panel, n)
            combined = covered | mask
            old = best.get(combined)
            if old is None or (len(candidate), candidate) < (len(old), old):
                best[combined] = candidate
    return list(best[goal]) if goal in best else None


def build(paths):
    pairs = []
    keys = set()
    grouped = defaultdict(list)
    for path in paths:
        raw = json.loads(path.read_text())
        rows = raw["pairs"] if isinstance(raw, dict) else raw
        for row in rows:
            parent = row["parent"]
            edges = row.get("secants", row.get("edges"))
            key = json.dumps([parent, edges], separators=(',', ':'))
            if key in keys:
                raise ValueError("Repeated parent/secants key")
            keys.add(key)
            result = discriminate(parent, edges)
            if (result["first_difference"] is None or
                    ("first" in row and (result["first_difference"], result["counts"])
                     != (row["first"], row["first_counts"]))):
                raise ArithmeticError(key)
            _, _, children = child_inputs(parent, edges)
            cap = max(CATALOG_CAP, result["first_difference"])
            left, right = [histogram(gram, cap) for gram in children]
            oracle = compare_from_counts(result["child_determinant"], left.__getitem__, right.__getitem__)
            if (oracle["counts"], oracle["first_difference"]) != (result["counts"], result["first_difference"]):
                raise ArithmeticError("Restricted coefficient queries disagree with full theta prefix")
            if isinstance(raw, dict) and "frozen_panel" in raw and "panel_counts" in row:
                measured = [[left[n], right[n]] for n in raw["frozen_panel"]]
                if measured != row["panel_counts"]:
                    raise ArithmeticError("Frozen counts disagree")
            delta = {i for i in range(1, CATALOG_CAP+1) if left[i] != right[i]}
            grouped[result["child_determinant"]].append(delta)
            pairs.append(dict(parent=parent, secants=edges, **result))
    pairs.sort(key=lambda r: (r["parent"], r["secants"]))
    catalog = [{"D": det, "pairs": len(group), "panel": smallest_panel(group)}
               for det, group in sorted(grouped.items())]
    widths = Counter("uncovered" if r["panel"] is None else str(len(r["panel"]))
                     for r in catalog)
    summary = dict(pair_count=len(pairs), determinants=len(grouped),
                   first_range=[min(r["first_difference"] for r in pairs),
                                max(r["first_difference"] for r in pairs)],
                   median_first=median(r["first_difference"] for r in pairs),
                   schiemann_range=[min(r["schiemann_bound"] for r in pairs),
                                    max(r["schiemann_bound"] for r in pairs)],
                   sturm_range=[min(r["sturm_bound"] for r in pairs),
                                max(r["sturm_bound"] for r in pairs)],
                   catalog_norm_cap=CATALOG_CAP, determinant_count_by_panel_size=dict(widths))
    return dict(summary=summary, determinant_catalog=catalog, pairs=pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path, nargs="+",
                        help="neighbour receipt, local-square rows, and/or determinant bands")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = build(args.sources)
    if args.output:
        # One complete certificate per line keeps the receipt readable and diffable.
        head = json.dumps(result["summary"], indent=2)
        catalog = ',\n'.join(json.dumps(r, separators=(',', ':'))
                             for r in result["determinant_catalog"])
        records = ',\n'.join(json.dumps(r, separators=(',', ':')) for r in result["pairs"])
        args.output.write_text('{"summary":'+head+',\n"determinant_catalog":[\n'+catalog+
                               '\n],\n"pairs":[\n'+records+'\n]}\n')
    if args.verify and result != json.loads(args.verify.read_text()):
        raise ArithmeticError("Adaptive receipt differs")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
