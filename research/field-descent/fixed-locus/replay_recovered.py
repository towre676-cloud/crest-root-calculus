"""Replay the 18 restored rows in fresh source-only directories (Python 3.10+, Bash)."""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

# Paths are under research/recovered/2026-12-07.
PASSES = {
    "IV": ("inert17-prime83-five-closures/inert17-final", "replay_all.sh",
           "five_completed_rows.json", 5),
    "V": ("inert17-prime41-five-closures/inert17-twist", "replay_twist.sh",
          "twist_five_completed_rows.json", 5),
    "VI": ("inert17-automated-reflection-six-closures/inert17-automated-reflection",
           "run_campaign.py", "six_completed_rows.json", 6),
    "VII": ("inert17-invariant-prime113-two-closures", "run_invariant_campaign.py",
            "two_completed_rows.json", 2),
}
COMPACT_REPLAY = Path(__file__).with_name("recovered_replay.json")


def compare(name, fresh, archived):
    new, old = fresh.read_bytes(), archived.read_bytes()
    if new == old:
        return "byte-identical"
    a, b = json.loads(new), json.loads(old)
    if name in ("VI", "VII") and fresh.name.startswith("cover_"):
        a.pop("seconds")
        b.pop("seconds")
        if a == b:
            return "cover elapsed time"
    if name == "VI" and fresh.name in ("height_3_2_-2_both.json", "height_3_2_1_both.json"):
        content = a["reflection"][1]["height"]["contents"]
        assert len(content) == 5
        for place in content:
            assert place.pop("method") == "reflection transport"
        if a == b:
            return "five reflection method annotations"
    raise ValueError(f"unexplained difference in pass {name} {fresh.name}")


def replay(name, archives, scratch):
    source, driver, final_file, count = PASSES[name]
    source = archives / source
    run = scratch / name
    run.mkdir()
    # Only executable source enters the work directory; no stored basis,
    # point list, sieve output or content partition can satisfy a dependency.
    for src in source.iterdir():
        if src.suffix in (".py", ".sh"):
            shutil.copyfile(src, run / src.name)
    commands = [[sys.executable, "basis_witnesses.py"],
                ["bash" if driver.endswith(".sh") else sys.executable, driver]]
    if name == "IV":
        commands.append([sys.executable, "mw_sieve.py"])
    if name == "VI":
        commands.append([sys.executable, str(Path(__file__).resolve()), "--direct-reflections"])
    log = scratch / (name + ".log")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1",
               PYTHONHASHSEED="0", PATH=str(Path(sys.executable).parent)+os.pathsep+os.environ["PATH"])
    env.pop("PYTHONOPTIMIZE", None)
    with log.open("w") as stream:
        for cmd in commands:
            proc = subprocess.run(cmd, cwd=run, env=env, stdout=stream, stderr=subprocess.STDOUT)
            if proc.returncode:
                stream.flush()
                raise RuntimeError(f"pass {name} failed at {cmd}\n{log.read_text()[-4000:]}")
    found = {}
    for file in sorted(run.glob("*.json")):
        found[file.name] = compare(name, file, source / file.name)
    assert found[final_file] == "byte-identical"
    rows = json.loads((run/final_file).read_bytes())["rows"]
    assert len(rows) == count and all(r["total_projective"]==24 for r in rows)
    return dict(point_list=final_file, sha256=hashlib.sha256((run/final_file).read_bytes()).hexdigest(),
                seed_fields=[[r["seed"],r["field_polynomial_ascending"]] for r in rows],
                per_row_projective=24, generated=found)


def direct_reflections():
    # Bypass the symmetry cache by starting an empty Height instance for
    # each transported path. Compare full isolation data and actual local
    # content patterns, including the place, ramification and residue degree.
    sys.path.insert(0, str(Path.cwd()))
    from height_driver import Campaign, Height
    for key in ((3,2,1),(3,2,-2),(7,13,1)):
        stem = "_".join(map(str,key))
        rows = json.loads(Path(f"height_{stem}_both.json").read_bytes())["reflection"]
        marked = [row for row in rows if any(place.get("method")=="reflection transport"
                                             for place in row["height"]["contents"])]
        assert len(marked) == 1
        row, = marked
        transported = dict(row["height"])
        direct = json.loads(json.dumps(Height(Campaign(*key)).reflection(row["path"],row["scales"])))
        left, right = direct.pop("contents"), transported.pop("contents")
        assert direct == transported
        for a, b in zip(left,right,strict=True):
            assert all(a[k]==b[k] for k in ("q","e","f","which","patterns"))
        print("direct reflection checked", key, "places",len(left))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives",type=Path,default=Path(__file__).resolve().parents[2]/"recovered/2026-12-07")
    parser.add_argument("--jobs",type=int,choices=range(1,5),default=4)
    parser.add_argument("--output",type=Path,help="write comparison receipt")
    parser.add_argument("--direct-reflections", action="store_true",help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.direct_reflections:
        direct_reflections()
        return
    with TemporaryDirectory() as tmp, ThreadPoolExecutor(max_workers=args.jobs) as pool:
        running={name:pool.submit(replay,name,args.archives.resolve(),Path(tmp)) for name in PASSES}
        result={name:task.result() for name,task in running.items()}
    # Validate the extra input copies included alongside the Pass VI proofs.
    sixth=args.archives / PASSES["VI"][0]
    for name, field in (("IV","prime83_certificate.json"),("V","twist_mw.json")):
        assert result[name]["generated"][field]=="byte-identical"
        assert (sixth/field).read_bytes()==(args.archives/PASSES[name][0]/field).read_bytes()
    distinct={(seed,tuple(field)) for row in result.values() for seed,field in row["seed_fields"]}
    assert len(distinct)==18
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+"\n")
    if COMPACT_REPLAY.is_file():
        assert result == json.loads(COMPACT_REPLAY.read_text())
    for name,r in result.items():
        print(name,r["point_list"],r["sha256"],dict(Counter(r["generated"].values())))
    print("18 distinct rows, 414 affine points and 18 points at infinity")


if __name__=="__main__":
    main()
