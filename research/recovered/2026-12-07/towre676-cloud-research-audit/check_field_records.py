"""Re-sum the public Linkwright and battery records from a Crest–Root checkout.

Python 3.10+. Use Crest–Root commit 4994880b5018e58feae2cc3454df71eb13b57557.
Run: python check_field_records.py path/to/crest-root-calculus
"""
import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    battery = json.loads((root / "applications/battery/benchmark.json").read_text(
        encoding="utf-8"))["strategies"]
    adaptive = battery["adaptive"]["held_out"]
    fixed = battery["fixed_300s"]["held_out"]
    adaptive_by_id = {r["held_out_cell"]: r["outcome"] for r in adaptive}
    fixed_by_id = {r["held_out_cell"]: r["outcome"] for r in fixed}
    assert len(adaptive) == len(fixed) == len(fixed_by_id) == 23
    assert adaptive_by_id == fixed_by_id
    assert list(fixed_by_id.values()).count("correct") == 12
    assert list(fixed_by_id.values()).count("deferred") == 11
    seconds = [sum(row["stop_s"] for row in policy) for policy in [fixed, adaptive]]
    assert seconds == [6900, 13020]
    print(f"All 23 cell decisions match. Fixed {seconds[0]} s, adaptive {seconds[1]} s.")
    source = (root / "linkwright/cartoner/field-data.js").read_text(encoding="utf-8")
    # The source assigns one JSON object. Parse its data without executing JavaScript.
    records = json.loads(source.strip().removeprefix("globalThis.fieldData = ")
                         .removesuffix(";"))["bench"]
    assert len(records) == 20
    for name, expected in [("raw", (5, 226452, 3)), ("screened", (4, 226431, 3))]:
        rows = [r["raw"] if name == "raw" else r for r in records.values()]
        outside = sum(r["outside"] for r in rows)
        hidden = sum(r["hidden"] for r in rows)
        affected = sum(r["outside"] > 0 for r in rows)
        assert (outside, hidden, affected) == expected
        print(f"{name}: {outside} of {hidden} hidden readings outside the bound, in {affected}/20 groups.")


if __name__ == "__main__":
    main()
