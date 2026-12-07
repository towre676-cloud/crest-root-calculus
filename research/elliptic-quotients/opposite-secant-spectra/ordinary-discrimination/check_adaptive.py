"""Replay the adaptive solver against the pinned 128-pair receipt and equality controls."""
from argparse import ArgumentParser
import json
from pathlib import Path

from adaptive import child_inputs, compare_from_counts, discriminate, discriminate_grams, histogram, theta_level


def check(recovered):
    receipt = json.loads((recovered / "family-receipt.json").read_text())
    first_receipt = json.loads((recovered / "panel-receipt.json").read_text())
    first_by_label = {r["source"]: r["first_difference"] for r in first_receipt["pairs"]}
    first_by_label.update((r["source"], r["first_difference"]) for r in receipt["pairs"]
                          if "first_difference" in r)
    bounds, firsts = [], []
    for row in receipt["pairs"]:
        result = discriminate(row["parent"], row["secants"])
        if result["first_difference"] != first_by_label[row["source"]]:
            raise AssertionError(row["source"])
        bounds.append(result["schiemann_bound"])
        firsts.append(result["first_difference"])
        _, _, children = child_inputs(row["parent"], row["secants"])
        left, right = [histogram(matrix, max(receipt["expanded_panel"])) for matrix in children]
        measured = [[left[n], right[n]] for n in receipt["expanded_panel"]]
        oracle = compare_from_counts(result["child_determinant"], left.__getitem__, right.__getitem__)
        if (oracle["first_difference"], oracle["counts"]) != (result["first_difference"], result["counts"]):
            raise AssertionError("Restricted coefficient schedule differs from full enumeration")
        if measured != row["expanded_panel_counts"]:
            raise AssertionError(row["source"])
    cube = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    shear = [[1, 1, 0], [1, 2, 0], [0, 0, 1]]
    eq = discriminate_grams(cube, shear)
    if theta_level(cube) != 4 or eq["first_difference"] is not None:
        raise AssertionError("Equality control failed")
    # The second isometric pair exercises the shape-bound equality branch.
    diagonal = [[2, 0, 0], [0, 5, 0], [0, 0, 7]]
    changed_basis = [[2, 2, 0], [2, 7, 0], [0, 0, 7]]
    eq = discriminate_grams(diagonal, changed_basis)
    if (eq["first_difference"] is not None or
            eq["equal_through"] != eq["schiemann_bound"] or
            eq["schiemann_bound"] >= eq["sturm_bound"]):
        raise AssertionError("Shape-bound equality control failed")
    return dict(pairs=len(firsts), largest_first_difference=max(firsts),
                shape_bound_range=[min(bounds), max(bounds)])


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("historical_panel", type=Path,
                        help="path to the recovered quotient-panel directory")
    print(json.dumps(check(parser.parse_args().historical_panel), indent=2))
