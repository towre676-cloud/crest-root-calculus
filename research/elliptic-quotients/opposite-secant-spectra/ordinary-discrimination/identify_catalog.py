"""Identify a promised catalogue child from D and adaptive ordinary coefficients."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path

from adaptive import child_inputs, discriminate_grams, histogram


def optimal_tree(representations, memberships, cap):
    """Minimize worst-case number of norm queries with known candidate classes."""
    # The full length-cap signatures have already been made distinct.
    size = len(representations)
    # Queries defining the same partition globally have identical decision power.
    # Group masks retain which classes share a response. Keep raw counts for output.
    partitions = {}
    for n in range(1, cap+1):
        by_value = defaultdict(int)
        for i, values in enumerate(representations):
            by_value[values[n]] |= 1 << i
        part = tuple(sorted(by_value.values()))
        if len(part) > 1:
            partitions.setdefault(part, (n, by_value))
    choice = {}

    @lru_cache(None)
    def feasible(mask, depth):
        if mask.bit_count() == 1:
            return True
        if depth == 0:
            return False
        tried = set()
        for part, (n, by_value) in partitions.items():
            restricted = tuple(sorted(m & mask for m in part if m & mask))
            if len(restricted) < 2 or restricted in tried:
                continue
            tried.add(restricted)
            if all(feasible(m, depth-1) for m in sorted(restricted,
                                                       key=int.bit_count, reverse=True)):
                choice[mask, depth] = (n, by_value)
                return True
        return False

    def tree(mask, depth):
        if mask.bit_count() == 1:
            return {"members": memberships[mask.bit_length()-1]}
        n, by_value = choice[mask, depth]
        return {"norm": n, "counts": {str(y): tree(m & mask, depth-1)
                                      for y, m in sorted(by_value.items()) if m & mask}}

    full = (1 << size) - 1
    for depth in range(size):
        if feasible(full, depth):
            return depth, tree(full, depth)
    raise ArithmeticError("Distinct finite signatures must admit a decision tree")


def identify(receipt, cap):
    groups = defaultdict(list)
    for row_index, row in enumerate(receipt["pairs"]):
        _, _, children = child_inputs(row["parent"], row["secants"])
        for side, gram in enumerate(children):
            counts = tuple(histogram(gram, cap))
            groups[row["child_determinant"]].append(([row_index, side], gram, counts))
    catalog = []
    for det, entries in sorted(groups.items()):
        by_counts = defaultdict(list)
        for name, gram, counts in entries:
            by_counts[counts].append((name, gram))
        signatures, memberships = [], []
        for counts, identical in by_counts.items():
            _, reference = identical[0]
            for _, gram in identical[1:]:
                if discriminate_grams(reference, gram)["first_difference"] is not None:
                    raise ValueError(f"Cap {cap} leaves unequal classes tied at D={det}")
            signatures.append(counts)
            memberships.append([name for name, _ in identical])
        depth, tree = optimal_tree(signatures, memberships, cap)
        # Traverse with the observation stream of every original child.
        for name, _, counts in entries:
            node = tree
            while "norm" in node:
                node = node["counts"][str(counts[node["norm"]])]
            if name not in node["members"]:
                raise ArithmeticError("Decision tree misidentified a member")
        catalog.append(dict(D=det, occurrences=len(entries), classes=len(signatures),
                            depth=depth, tree=tree))
    summary = dict(norm_cap=cap, determinants=len(catalog),
                   child_occurrences=sum(row["occurrences"] for row in catalog),
                   isometry_classes=sum(row["classes"] for row in catalog),
                   determinants_by_depth=dict(sorted(Counter(str(row["depth"])
                                                    for row in catalog).items())))
    return dict(summary=summary, leaf_convention="zero-based [adaptive receipt pair index, side]",
                catalog=catalog)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--cap", type=int, default=600)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = identify(json.loads(args.receipt.read_text()), args.cap)
    if args.output:
        args.output.write_text(json.dumps(result, separators=(',', ':'))+'\n')
    if args.verify and result != json.loads(args.verify.read_text()):
        raise ArithmeticError("Catalogue tree differs from receipt")
    print(json.dumps(result["summary"], indent=2))
