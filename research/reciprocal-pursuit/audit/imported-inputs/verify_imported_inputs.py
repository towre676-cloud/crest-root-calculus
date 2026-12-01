"""Check exact imported sources; optionally reconstruct their PARI arithmetic.

Default mode uses only the standard library. --rebuild requires cypari2/PARI.
It reconstructs the S-class certificate, uses its freshly produced result in
the Selmer upper bound, then runs the original exact local-height/basis verifier.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import ast
import importlib.util
import json
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_text())


def run(script, cwd, *arguments, environment=None):
    result = subprocess.run([sys.executable, "-B", str(script), *map(str, arguments)],
                            cwd=cwd, env=environment, check=True,
                            text=True, capture_output=True)
    print(result.stdout, end="", flush=True)
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O or -OO; source assertions must remain active.")
    manifest = read(HERE / "PROVENANCE.json")
    for member in manifest["members"]:
        path = HERE / member["destination"]
        blob = path.read_bytes()
        assert len(blob) == member["size"]
        assert sha256(blob).hexdigest() == member["sha256"]
        if path.suffix == ".py":
            ast.parse(blob.decode(), filename=str(path))
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        digest, relative = line.split("  ", 1)
        assert sha256((HERE / relative).read_bytes()).hexdigest() == digest
    source = HERE / "selmer/source"
    local = HERE / "local-reduction/source"
    descent = read(source / "wdesc.json")
    quadrics = read(local / "selmer_quadrics.json")
    assert descent["FY"] == quadrics["field"]
    assert descent["curve"] == quadrics["cubic_coefficients"]
    certificate = read(source / "w-class.json")
    assert certificate["S"] == [2,3,5,7,11,13,17,19,23,151]
    assert certificate["after_dyadic_tests"] == [0,1]
    expected = read(local / "full-basis.json")
    assert expected == read(local / "independent-full-basis.json")
    assert all(row[-2:] == [1,0] for rows in expected["finite_local_rows"].values() for row in rows)
    print(f"PASSED exact hashes for {len(manifest['members'])} imported members and the bundle manifest.")
    print("PASSED identity of the Selmer and local-reduction field/model inputs.")
    if not options.rebuild:
        print("Archived arithmetic was not reconstructed. Use --rebuild with PARI/cypari2 for that step.")
        return
    if importlib.util.find_spec("cypari2") is None:
        raise SystemExit("--rebuild requires cypari2/PARI; no reconstruction was performed.")
    with tempfile.TemporaryDirectory(prefix="gaussian-imported-rebuild-") as directory:
        fresh = Path(directory) / "w-class-generated.json"
        run(source / "w_class_certificate.py", source, source / "wdesc.json", fresh)
        actual = read(fresh)
        assert actual["H"] == certificate["H"] and actual["S"] == certificate["S"]
        assert actual["after_dyadic_tests"] == [0,1]
        assert actual["W_is_H_i"] and actual["W_S_class_odd"]
        assert actual["S_unit_rank_mod_2"] == 72
        environment = {**os.environ, "W_CLASS_CERT": str(fresh), "PYTHONUNBUFFERED": "1"}
        run(source / "w_descent.py", source, environment=environment)
        raw = run(local / "verify_full_basis.py", local, local)
        rebuilt = json.loads(raw)
        assert rebuilt["relative_canonical_height_strict_lower"] == "19/10"
        assert rebuilt["index_after_separate_two_independence_check"] == 1
        for p, rows in expected["finite_local_rows"].items():
            assert sorted(rebuilt["finite_local_rows"][p]) == sorted(rows)
    print("PASSED fresh unconditional S-class/Selmer and local-reduction reconstructions.")


if __name__ == "__main__":
    main()
