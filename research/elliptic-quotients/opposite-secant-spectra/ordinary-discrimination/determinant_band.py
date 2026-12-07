"""Exhaustively classify opposite secants in a new interval of child determinants."""
import argparse
from collections import Counter, defaultdict
import importlib.util
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DELAY = HERE.parent / "delay"
PANEL = (77, 269, 341, 392, 444, 540)


def upstream():
    spec = importlib.util.spec_from_file_location("delay_census", DELAY / "census.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def classify(lower, upper, parents, shells, square_shells=None):
    c = upstream()
    field = c.residue_field(-4, 3)
    by_minima = defaultdict(list)
    totals = Counter()
    cases = []
    primes = {}
    enumerated = subprocess.check_output([parents, str(upper)], text=True)
    for line in enumerated.splitlines():
        parent = tuple(map(int, line.split()))
        det, a, b, height, u, v, w = parent
        if not lower < 9 * det <= upper:
            continue
        totals["reduced_matrices"] += 1
        gram = ((a, u, v), (u, b, w), (v, w, height))
        g = c.gram_matrix(gram)
        bucket = by_minima[det, a, b, height]
        if any(g.qfisom(h) for h in bucket):
            continue
        bucket.append(g)
        totals["parent_classes"] += 1
        if det not in primes:
            primes[det] = tuple(map(int, c.pari.factor(det)[0]))
        obstruction = c.local_obstruction(parent, primes[det])
        partitions = c.secant_pairs(gram, g, field)
        totals["nonisometric_pairs"] += len(partitions)
        if obstruction:
            totals["locally_obstructed_pairs"] += len(partitions)
        else:
            cases.extend((parent, edges, 0) for edges in partitions)

    # This first pass is a rejection filter only. Every survivor goes to the
    # complete parent-neighbour test from the original census.
    early = c.shell_batch(shells, 72, cases)
    pending = []
    for i, (_, row) in enumerate(zip(cases, early, strict=True)):
        delta, _, _, product, _ = row
        if product:
            totals["product_pairs"] += 1
        elif delta:
            totals["square_separated"] += 1
        else:
            pending.append((i, cases[i]))
    certificates, _ = c.neighbour_comparison(square_shells or shells, pending, field)
    pairs = []
    for i, case in pending:
        method, delta, _ = certificates[i]
        if delta:
            if delta <= 72:
                raise ArithmeticError("Two square-count methods disagree")
            totals["square_separated"] += 1
            continue
        parent, edges, _ = case
        det, a, b, z, u, v, w = parent
        gram = ((a, u, v), (u, b, w), (v, w, z))
        forms = [c.gram_matrix(c.sublattice(gram, c.cross(*edge), 3)) for edge in edges]
        if (forms[0].qfisom(forms[1]) or any(int(q.matdet()) != 9 * det for q in forms)
                or any(int(q.qfrep(1)[0]) for q in forms)):
            raise ArithmeticError("Invalid realized child pair")
        # PARI qfrep counts each sign pair once. Increase the cap until a
        # witness appears; prior nonisometry guarantees termination in rank 3.
        cap = max(PANEL)
        while True:
            counts = [q.qfrep(cap) for q in forms]
            first = next((n for n in range(1, cap + 1)
                          if counts[0][n - 1] != counts[1][n - 1]), None)
            if first:
                break
            cap *= 2
        def signed(n):
            return [2 * int(row[n - 1]) for row in counts]
        totals[method] += 1
        pairs.append({"parent": parent, "edges": edges, "D": 9 * det, "proof": method,
                      "parent_sturm_bound": c.sturm_bound(c.gram_matrix(gram), c.gram_matrix(gram)),
                      "first": first, "first_counts": signed(first),
                      "panel_counts": [signed(n) for n in PANEL]})
    totals["square_equal"] = len(pairs)
    totals["jacobian_pairs"] = totals["square_separated"] + len(pairs)
    if totals["nonisometric_pairs"] != sum(totals[key] for key in
            ("jacobian_pairs", "product_pairs", "locally_obstructed_pairs")):
        raise ArithmeticError("Pair counts do not reconcile")
    return {"lower_exclusive": lower, "upper_inclusive": upper,
            "frozen_panel": PANEL, "counts": dict(totals), "pairs": pairs}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("lower", type=int)
    p.add_argument("upper", type=int)
    p.add_argument("--verify", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--reference-shells", action="store_true",
                   help="use the original volume enumerator for the Sturm certificates")
    args = p.parse_args()
    if not 0 <= args.lower < args.upper <= 9_000_000:
        p.error("require 0 <= lower < upper <= 9000000")
    with TemporaryDirectory() as directory:
        bins = [str(Path(directory) / program) for program in ("parents", "shells")]
        for name, binary in zip(("parents", "shells"), bins):
            subprocess.run(["g++", "-O3", "-std=c++17", str(DELAY / (name + ".cpp")),
                            "-o", binary], check=True)
        square_shells = None
        if not args.reference_shells:
            square_shells = str(Path(directory) / "square_shells")
            subprocess.run(["g++", "-O3", "-std=c++17", str(HERE / "square_shells.cpp"),
                            "-o", square_shells], check=True)
        data = json.dumps(classify(args.lower, args.upper, *bins, square_shells), indent=2) + "\n"
    if args.verify and json.loads(data) != json.loads(args.verify.read_text()):
        raise ArithmeticError("Band differs from the receipt")
    if args.output:
        args.output.write_text(data)
    print(data if not args.output and not args.verify else json.loads(data)["counts"])


if __name__ == "__main__":
    main()
