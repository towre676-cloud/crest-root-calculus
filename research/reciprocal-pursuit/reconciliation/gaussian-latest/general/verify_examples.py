"""Check exact map recognition and all normalization boundary cases in examples.json."""

import json
from pathlib import Path

from gaussian_pullback import census, polynomial
from recognize import run


HERE = Path(__file__).resolve().parent


def verify():
    examples = json.loads((HERE / "examples.json").read_text())
    results = []
    for example in examples:
        payload = json.loads((HERE / example["input"]).read_text())
        if example["mode"] == "recognition":
            result = run(payload["curve"])
            assert result["map_exists"] == example["map_exists"]
        else:
            result = census(polynomial(payload["numerator"]),
                            polynomial(payload["denominator"]))
        for key in ("count", "max_x_height_squared"):
            if key in example:
                assert result[key] == example[key], (example["name"], result)
        if "pole_point_count" in example:
            poles = [p for p in result["points"] if "base infinity" in p["kind"]]
            assert len(poles) == example["pole_point_count"]
        if example.get("map_exists") is False:
            assert polynomial(payload["curve"]).eval(0) == 1
        results.append({
            "name": example["name"],
            "mode": example["mode"],
            "map_exists": result.get("map_exists"),
            "point_count": result.get("count"),
            "max_x_height_squared": result.get("max_x_height_squared"),
        })
    return results


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
