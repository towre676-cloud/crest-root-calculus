"""Exact fixed-panel optimization on the 280 original pairs and fresh band scoring."""
import argparse
from functools import lru_cache
import json
from pathlib import Path

from adaptive import child_inputs, histogram

HERE = Path(__file__).resolve().parent
FROZEN = (77, 269, 341, 392, 444, 540)
CAP = 600


def differences(rows):
    out = []
    for row in rows:
        _, _, children = child_inputs(row["parent"], row.get("secants", row.get("edges")))
        left, right = (histogram(q, CAP) for q in children)
        out.append({i for i in range(1, CAP+1) if left[i] != right[i]})
    return out


def minimum_cover(rows):
    """Test budgets in order; prune only by set containment and disjoint options."""
    if any(not row for row in rows):
        raise ValueError("Some pair has no witness within the panel search cap")
    columns = {n: sum(1 << i for i, row in enumerate(rows) if n in row)
               for n in range(1, CAP+1)}
    maximal = []
    for norm, mask in sorted(columns.items(), key=lambda item: (-item[1].bit_count(), item[0])):
        if mask and not any(mask & other == mask for _, other in maximal):
            maximal.append((norm, mask))
    options = [[j for j, (_, mask) in enumerate(maximal) if mask >> i & 1]
               for i in range(len(rows))]
    order = sorted(range(len(rows)), key=lambda i: (len(options[i]), i))
    option_sets = [sum(1 << j for j in row) for row in options]

    @lru_cache(maxsize=1_000_000)
    def solve(remaining, budget):
        if not remaining:
            return ()
        if not budget:
            return None
        branch = None
        union = needed = 0
        for i in order:
            if remaining >> i & 1:
                if branch is None:
                    branch = options[i]
                # Each of these rows must spend a distinct norm.
                if not (option_sets[i] & union):
                    needed += 1
                    union |= option_sets[i]
                    if needed > budget:
                        return None
        if budget == 1:
            return next(((maximal[j][0],) for j in branch
                         if maximal[j][1] & remaining == remaining), None)
        ranked = sorted(branch, key=lambda j: (-(maximal[j][1] & remaining).bit_count(),
                                                maximal[j][0]))
        for j in ranked:
            norm, covered = maximal[j]
            tail = solve(remaining & ~covered, budget-1)
            if tail is not None:
                return (norm, *tail)
        return None

    for k in range(len(rows)+1):
        solution = solve((1 << len(rows))-1, k)
        if solution is not None:
            return {"pairs": len(rows), "minimum": k, "panel": sorted(solution),
                    "undominated_columns": len(maximal),
                    "largest_impossible_budget": k-1}


def score(rows, panel):
    return sum(bool(row.intersection(panel)) for row in rows)


def run(bands):
    neighbours = json.loads((HERE / "neighbour-certificates.json").read_text())["pairs"]
    sturm = json.loads((HERE.parent / "delay/local-square.json").read_text())
    train = differences(neighbours + sturm)
    misses = [row for row in train if not row.intersection(FROZEN)]
    optimal = minimum_cover(train)
    repair = minimum_cover(misses)
    panels = {"frozen_six": list(FROZEN), "refitted_eight": optimal["panel"],
              "frozen_plus_repair": sorted(set(FROZEN).union(repair["panel"]))}
    def performance(rows):
        return {name: score(rows, panel) for name, panel in panels.items()}
    controls = []
    previous = 200000
    for filename in bands:
        band = json.loads(filename.read_text())
        if band["lower_exclusive"] < previous:
            raise ValueError("External test bands must be disjoint from the census and ordered")
        previous = band["upper_inclusive"]
        rows = differences(band["pairs"])
        controls.append({"lower_exclusive": band["lower_exclusive"], "upper_inclusive": previous,
                         "pairs": len(rows), "separated": performance(rows)})
    return {"calibration_determinant_cap": 200000, "norm_cap_inclusive": CAP,
            "panels": panels, "full_refit": optimal, "minimum_additions_to_frozen": repair,
            "original_280_scores": performance(train), "out_of_range_scores": controls}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bands", nargs="*", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    data = run(args.bands)
    if args.verify and data != json.loads(args.verify.read_text()):
        raise ArithmeticError("Fixed-panel calculation differs from receipt")
    rendered = json.dumps(data, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered)
    print(rendered, end="")
