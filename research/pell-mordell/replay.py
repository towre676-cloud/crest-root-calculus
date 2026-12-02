"""Recompute the published all-iterate certificates and cross-check direct fibres."""
import json
from pathlib import Path
from all_iterates import complete_census
from pell_fibres import census, check, point_labels

def main():
    check()
    receipts = sorted((Path(__file__).resolve().parent / "receipts").glob("*.json"))
    if len(receipts) != 16:
        raise ValueError("Expected the sixteen reference certificates.")
    for path in receipts:
        expected = json.loads(path.read_text())
        d, e, field = expected["d"], expected["e"], expected["field"]
        actual = complete_census(d, e, field)
        for key in ("modular_exclusions","thue_jobs","occupied","thueinit_flag",
                    "all_positive_indices_complete"):
            if actual[key] != expected[key]:
                raise ArithmeticError(f"{path.name}: mismatch in {key}")
        occupied = {row["n"]: row["point_count"] for row in actual["occupied"]}
        for n in range(1, 257):
            direct = census(n, d, e, field, use_theorem=False)
            if direct["point_count"] != occupied.get(n, 0):
                raise ArithmeticError(f"{path.name}: direct fibre mismatch at {n}")
            if direct["point_count"] != len(point_labels(direct)):
                raise ArithmeticError(f"{path.name}: point label mismatch at {n}")
        print(f"{path.stem}: {occupied}")
    print("All 16 certificates reproduced.")

if __name__ == "__main__":
    main()
