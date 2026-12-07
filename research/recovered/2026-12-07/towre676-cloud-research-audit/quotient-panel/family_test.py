"""Stress-test the frozen panel and replay an enlarged 128-pair panel."""
import json
from replay import HERE, NORM_CAP, PANEL, cases, run, two_counts


EXPANDED_PANEL = [77, 269, 341, 392, 444, 540]
PARAMETERS = [1, 2, 4, 5, 6, 7]


def family_test():
    base = cases()
    baseline = run()
    edges = base[-1][-1]
    test = []
    for t in PARAMETERS:
        # Q_t = Q_0 + 36t(x-y)^2 with the same two secants.
        parent = [160*(1+18*t), 5+36*t, 5+36*t, 8, 1-36*t, 2, 2]
        assert t % 5 != 3 and 9 * parent[0] <= 200_000
        test.append((f"explicit family t={t}", "neighbour_isometry", parent, edges))
    records = []
    total_coverage = [0] * len(EXPANDED_PANEL)
    for i, (label, category, parent, secants) in enumerate(base + test):
        left, right = two_counts(parent, secants)
        counts = [[left[n], right[n]] for n in EXPANDED_PANEL]
        assert any(l != r for l, r in counts)
        for j, (l, r) in enumerate(counts):
            total_coverage[j] += int(l != r)
        record = {"source": label, "category": category, "parent": parent,
                  "secants": secants, "expanded_panel_counts": counts}
        if i >= len(base):
            t = PARAMETERS[i - len(base)]
            first = next(n for n in range(1, NORM_CAP+1) if left[n] != right[n])
            assert first == 5+36*t
            record.update(t=t, first_difference=first,
                          frozen_panel_separators=[n for n in PANEL if left[n] != right[n]])
        records.append(record)
    assert len(records) == 128
    assert baseline["minimum_cardinality_within_cap"] == len(EXPANDED_PANEL) == 6
    observed = [r["t"] for r in records[-6:] if r["frozen_panel_separators"]]
    assert observed == [5, 7]
    return {"frozen_panel": PANEL, "frozen_panel_training_pairs": 122,
            "additional_family_parameters": PARAMETERS, "frozen_separates_parameters": observed,
            "expanded_panel": EXPANDED_PANEL, "expanded_pair_count": len(records),
            "expanded_separation_counts": total_coverage, "minimum_within_norm_cap_600": 6,
            "pairs": records}


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = family_test()
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + chr(10), encoding="utf-8")
    else:
        assert result == json.loads((HERE / "family-receipt.json").read_text(encoding="utf-8"))
    print(json.dumps({k: v for k, v in result.items() if k != "pairs"}, indent=2))
