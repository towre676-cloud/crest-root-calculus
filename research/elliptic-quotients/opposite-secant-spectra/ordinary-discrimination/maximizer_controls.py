"""Square-index negative controls for both determinant-299520 maximizers."""
from pathlib import Path
import json
from adaptive import child_inputs, dot, histogram, vectors


def run():
    rows = json.loads(Path(__file__).with_name("band-300000.json").read_text())["pairs"]
    seeds = sorted((r for r in rows if r["D"] == 299520 and r["first"] == 524),
                   key=lambda r: r["parent"])
    if len(seeds) != 2:
        raise ValueError("Expected both census maximizers")
    for shift, degree in ((-72, 30), (72, 42), (72*65, 90)):
        for seed in seeds:
            parent = seed["parent"].copy()
            # det of the unchanged upper binary block is 64 on both parents.
            parent[0] += 64*shift
            parent[3] += shift
            gram, normals, children = child_inputs(parent, seed["edges"])
            n = degree**2
            counts = [0, 0]
            for norm, point in vectors(gram, n):
                if norm == n:
                    for i, normal in enumerate(normals):
                        counts[i] += dot(point, normal) % 3 == 0
            if counts[0] == counts[1] or counts != [histogram(g, n)[n] for g in children]:
                raise ArithmeticError("Missing square discrepancy or mismatch of enumerations")
            yield {"original_last_diagonal": seed["parent"][3], "shift": shift,
                   "new_last_diagonal": parent[3], "square_degree": degree,
                   "ordinary_norm": n, "counts": counts}


if __name__ == "__main__":
    print(json.dumps(list(run()), indent=2))
