"""Recover the neighbour-isometry stratum of the opposite-secant census."""
import argparse
from collections import Counter, defaultdict, deque
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def unpack(row):
    d, a, b, c, u, v, w = row
    return ((a,u,v),(u,b,w),(v,w,c))


def package(root):
    src = root / "research/elliptic-quotients/opposite-secant-spectra/delay"
    spec = spec_from_file_location("delay_census", src / "census.py")
    census = module_from_spec(spec)
    spec.loader.exec_module(census)
    return src, census


def candidates(src, low, high, directory):
    binaries = []
    for path in [src / "parents.cpp", Path(__file__).with_name("neighbour_sieve.cpp")]:
        binary = Path(directory) / path.stem
        subprocess.run(["g++", "-O3", "-Wall", "-Wextra", "-Werror", "-std=c++17",
                        str(path), "-o", str(binary)], check=True)
        binaries.append(binary)
    parents = subprocess.check_output([binaries[0], str(high)], text=True).splitlines()
    interval = [r for r in parents if 9*int(r.split(None,1)[0]) > low]
    hit = subprocess.run([binaries[1]], input="\n".join(interval), text=True,
                         capture_output=True, check=True)
    return len(interval), [tuple(map(int,r.split())) for r in hit.stdout.splitlines()]


def find_isometries(forms):
    for j in (0,1):
        pairing = (2+j, 3-j)
        transforms = [forms[i].qfisom(forms[k]) for i,k in enumerate(pairing)]
        if all(transforms):
            for i,(k,t) in enumerate(zip(pairing,transforms)):
                assert abs(int(t.matdet())) == 1 and t.mattranspose()*forms[k]*t == forms[i]
            return pairing, transforms
    return None


def family_alignment(root, c, rows):
    """Map the seven published family presentations to census parent and secant orbits."""
    orig = root / "research/recovered/2026-12-07/towre676-cloud-research-audit/quotient-panel"
    archived = json.loads((orig / "family-receipt.json").read_text())["pairs"]
    alignment = []
    for source in (r for r in archived if r["category"] == "neighbour_isometry"):
        g = c.gram_matrix(unpack(source["parent"]))
        matches = []
        for i,row in enumerate(rows):
            if source["parent"][0] != row["parent"][0]:
                continue
            h = c.gram_matrix(unpack(row["parent"]))
            start = g.qfisom(h)
            if not start:
                continue
            generators = c.pari.qfauto(h)[1]
            queue, seen = deque([start]), set()
            while queue:
                transform = queue.popleft()
                matrix = c.matrix_entries(transform)
                image = tuple(tuple(sorted(c.act(matrix,p,3) for p in e)) for e in source["secants"])
                if image in seen:
                    continue
                seen.add(image)
                target = tuple(tuple(sorted(tuple(p) for p in e)) for e in row["secants"])
                if image == target or image == target[::-1]:
                    assert transform.mattranspose()*h*transform == g
                    matches.append({"t":source.get("t",0), "neighbour_row":i+1,
                                    "reverse_sides":image!=target, "parent_transform":matrix})
                    break
                queue.extend(a*transform for a in generators)
        if len(matches)!=1:
            raise ArithmeticError(f"Family match count {len(matches)} for {source['source']}")
        alignment.extend(matches)
    if len(alignment)!=7 or len({r["neighbour_row"] for r in alignment})!=7:
        raise ArithmeticError("Expected seven distinct census rows for the archived family")
    return alignment


def recover(root, low, high):
    src, c = package(root)
    from neighbours import neighbour_basis
    with TemporaryDirectory() as tmp:
        total, candidates_ = candidates(src,low,high,tmp)
    field = c.residue_field(-4,3)
    by_minima = defaultdict(list)
    primes = {}
    counters = Counter()
    rows = []
    for entry in candidates_:
        *parent, mask = entry
        d = parent[0]
        if d not in primes:
            primes[d] = list(map(int,c.pari.factor(d)[0]))
        if c.local_obstruction(parent,primes[d]):
            continue
        gram = unpack(parent)
        g = c.gram_matrix(gram)
        key = tuple(parent[:4])
        if any(g.qfisom(other) for other in by_minima[key]):
            continue
        by_minima[key].append(g)
        points = sorted(c.normal_partition(gram,field)[0])
        for edges in c.secant_pairs(gram,g,field):
            edge = next(e for e in edges if points[0] in e)
            j = points.index(next(p for p in edge if p != points[0]))
            if not (mask & (1<<(j-1))):
                continue
            counters["surviving_partitions"] += 1
            children = [c.gram_matrix(c.sublattice(gram,c.cross(*e),3)) for e in edges]
            if any(int(h.qfrep(1)[0]) for h in children):
                continue
            bases = [neighbour_basis(g,3,point) for edge in edges for point in edge]
            forms = [b.mattranspose()*g*b for b in bases]
            matching = find_isometries(forms)
            if matching is None:
                continue
            pairing, maps = matching
            if children[0].qfisom(children[1]):
                raise ArithmeticError("Inconsistent child-isometry classification")
            rows.append({"parent":parent, "secants":edges,
                         "scaled_neighbour_bases":[c.matrix_entries(3*b) for b in bases],
                         "right_partners":[j-2 for j in pairing],
                         "left_to_right":[c.matrix_entries(t) for t in maps]})
    result = {"child_determinant_interval_open_closed":[low,high], "reduced_parents":total,
            "parents_passing_fingerprint":len(candidates_),
            "surviving_partitions":counters["surviving_partitions"],
            "neighbour_isometry_pairs":len(rows), "pairs":rows}
    if low == 0 and high == 200_000:
        result["family_alignment"] = family_alignment(root,c,rows)
    return result


def lookup_repo():
    return next((p for p in Path(__file__).resolve().parents
                 if (p / "research/elliptic-quotients").is_dir()), None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=lookup_repo())
    parser.add_argument("--low", type=int, default=0, help="exclusive lower child determinant")
    parser.add_argument("--high", type=int, default=200_000, help="inclusive upper child determinant")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.repo is None or not 0 <= args.low < args.high <= 9_000_000:
        parser.error("supply a repository root and a valid determinant interval")
    result = recover(args.repo.resolve(),args.low,args.high)
    from score_frozen import write_rows
    write_rows(args.output,result)
    print({k:v for k,v in result.items() if k not in {"pairs","family_alignment"}})
