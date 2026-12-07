"""Replay the paired theta separation calculation with Python 3.10+."""
import argparse
from functools import lru_cache
from hashlib import sha1
from itertools import product
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
REVISION = "4994880b5018e58feae2cc3454df71eb13b57557"
FILE_BLOBS = {
    "local-square.json": "939fd8107f361d9e2c30f368dce9cca791a8eee8",
    "census-200000.json": "9402e95d8e1d836be76b8d21a03bd7673349b88d",
}
NORM_CAP = 600
PANEL = [108, 189, 252, 309, 392, 557]


def upstream_json(name):
    raw = (HERE / name).read_bytes()
    header = b"blob " + str(len(raw)).encode("ascii") + bytes([0])
    if sha1(header + raw).hexdigest() != FILE_BLOBS[name]:
        raise ValueError(f"Source file differs from its pinned Git blob: {name}")
    return json.loads(raw)


def cases():
    rows = upstream_json("local-square.json")
    output = []
    for row_id, row in enumerate(rows, 1):
        category = "local" if "local_obstructions" in row else "residual"
        output.append((f"local-square.json row {row_id}", category, row["parent"], row["edges"]))
    sample = upstream_json("census-200000.json")["smallest_square_isospectral"]
    if sample["proof"] != "neighbour_isometry":
        raise ValueError("Unexpected determinant-1440 record")
    g = sample["parent_gram"]
    output.append(("census-200000.json smallest_square_isospectral", "neighbour_isometry",
                   [sample["gram_determinant"] // 9, g[0][0], g[1][1], g[2][2],
                    g[0][1], g[0][2], g[1][2]], sample["secants"]))
    identifiers = {json.dumps([parent, edges]) for _, _, parent, edges in output}
    assert len(identifiers) == len(output) == 122
    return output


def cross(left, right):
    return [left[(i + 1) % 3] * right[(i + 2) % 3] -
            left[(i + 2) % 3] * right[(i + 1) % 3] for i in range(3)]


def terms(matrix):
    a, u, v = matrix[0]
    _, b, w = matrix[1]
    _, _, c = matrix[2]
    return a, b, c, u, v, w


def lattice_vectors(matrix, cap):
    a, b, c, u, v, w = terms(matrix)
    det = a*b*c + 2*u*v*w - a*w*w - b*v*v - c*u*u
    assert det > 0 and a > 0 and a*b > u*u
    # Cauchy-Schwarz for the Gram inner product gives x_i^2 <= cap (G^-1)_ii.
    cofactors = [b*c - w*w, a*c - v*v, a*b - u*u]
    boxes = [isqrt(cap * cofactor // det) for cofactor in cofactors]
    for x, y, z in product(*(range(-bound, bound+1) for bound in boxes)):
        norm = a*x*x + b*y*y + c*z*z + 2*(u*x*y + v*x*z + w*y*z)
        if norm <= cap:
            yield x, y, z, norm


def two_counts(parent, edges):
    det, a, b, c, u, v, w = parent
    gram = [[a, u, v], [u, b, w], [v, w, c]]
    assert det == a*b*c + 2*u*v*w - a*w*w - b*v*v - c*u*u
    normals = [cross(*edge) for edge in edges]
    counts = [[0] * (NORM_CAP + 1) for _ in normals]
    for x, y, z, n in lattice_vectors(gram, NORM_CAP):
        for orientation, (l, m, r) in enumerate(normals):
            if (l*x + m*y + r*z) % 3 == 0:
                counts[orientation][n] += 1
    # Independent presentation: construct a determinant-three basis of each
    # congruence kernel, then enumerate its ordinary ternary quadratic form.
    for normal, expected in zip(normals, counts):
        pivot = next(i for i in range(3) if normal[i] % 3)
        basis = [[int(i == j) for j in range(3)] for i in range(3)]
        for j in range(3):
            basis[pivot][j] = (3 if j == pivot else
                               -normal[j] * pow(normal[pivot], -1, 3) % 3)
        child = [[sum(basis[k][i] * gram[k][l] * basis[l][j]
                      for k in range(3) for l in range(3))
                  for j in range(3)] for i in range(3)]
        actual = [0] * (NORM_CAP + 1)
        for _, _, _, n in lattice_vectors(child, NORM_CAP):
            actual[n] += 1
        assert expected == actual
    return counts


def prove_optimal(differences):
    # A column covers exactly the pairs that differ at that norm.
    all_columns = {sum(1 << i for i, row in enumerate(differences) if n in row)
                   for n in range(1, NORM_CAP+1)}
    maximal = []
    for mask in sorted(all_columns - {0}, key=lambda m: (-m.bit_count(), m)):
        if not any(mask & other == mask for other in maximal):
            maximal.append(mask)
    row_options = [[mask for mask in maximal if mask & (1 << i)]
                   for i in range(len(differences))]
    order = sorted(range(len(differences)), key=lambda i: len(row_options[i]))

    @lru_cache(None)
    def possible(remaining, budget):
        if not remaining:
            return True
        if budget == 0:
            return False
        row = next(i for i in order if remaining & (1 << i))
        if budget == 1:
            return any(mask & remaining == remaining for mask in row_options[row])
        return any(possible(remaining & ~mask, budget-1) for mask in row_options[row])

    assert not possible((1 << len(differences)) - 1, len(PANEL)-1)
    return len(maximal), possible.cache_info().misses


def run():
    if not __debug__:
        raise RuntimeError("Enable Python assertions for replay.")
    pairs = []
    differences = []
    for identifier, category, parent, edges in cases():
        left, right = two_counts(parent, edges)
        delta = {n for n in range(1, NORM_CAP+1) if left[n] != right[n]}
        assert all(isqrt(n)**2 != n for n in delta)
        assert delta.intersection(PANEL)
        differences.append(delta)
        pairs.append({"source": identifier, "category": category, "parent": parent,
                      "secants": edges, "first_difference": min(delta),
                      "first_difference_counts": [left[min(delta)], right[min(delta)]],
                      "panel_counts": [[left[n], right[n]] for n in PANEL]})
    maximal, states = prove_optimal(differences)
    return {"pinned_upstream_revision": REVISION, "norm_cap": NORM_CAP,
            "pair_count": len(pairs), "panel": PANEL,
            "pairwise_cover_counts": [sum(n in d for d in differences) for n in PANEL],
            "maximum_first_difference": max(min(d) for d in differences),
            "minimum_cardinality_within_cap": len(PANEL),
            "nonempty_undominated_columns": maximal, "lower_bound_search_states": states,
            "pairs": pairs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write a newly computed receipt")
    args = parser.parse_args()
    result = run()
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + chr(10), encoding="utf-8")
    else:
        expected = json.loads((HERE / "panel-receipt.json").read_text(encoding="utf-8"))
        assert result == expected
    print(json.dumps({k: v for k, v in result.items() if k != "pairs"}, indent=2))


if __name__ == "__main__":
    main()
