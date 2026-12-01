"""Extract exact small imported proof sources, retaining every archive hash."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from hashlib import sha256
import json

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "reconciliation/downloads/Gaussian-quintic-rank-torsors-and-termination.zip"
OUTPUT = Path(__file__).with_name("imported-inputs")


def digest(blob):
    return sha256(blob).hexdigest()


top_blob = SOURCE.read_bytes()
top_step = {"file": str(SOURCE.relative_to(ROOT)), "size": len(top_blob), "sha256": digest(top_blob)}
archives = {"latest": (ZipFile(BytesIO(top_blob)), [top_step])}


def descend(parent, child, member):
    archive, provenance = archives[parent]
    blob = archive.read(member)
    archives[child] = (ZipFile(BytesIO(blob)), provenance + [
        {"member": member, "size": len(blob), "sha256": digest(blob)}])


descend("latest", "complete", "prior/Gaussian-quintic-complete-replay.zip")
descend("complete", "earlier", "inputs/Gaussian-quintic-proof-and-replays.zip")
descend("earlier", "collected", "inputs/Mordell-Proofs-and-Replay.zip")
descend("collected", "three_classes", "prior/Gaussian-Quintic-Three-Classes-Replay.zip")
descend("three_classes", "working", "inputs/gaussian-quintic-em74-77-complete.zip")

members = []


def extract(archive_name, member, destination):
    archive, chain = archives[archive_name]
    blob = archive.read(member)
    assert len(blob) < 100_000 and not member.endswith((".zip", ".bin"))
    target = OUTPUT / destination
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(blob)
    assert digest(target.read_bytes()) == digest(blob)
    members.append({"destination": destination, "size": len(blob), "sha256": digest(blob),
                    "archive_chain": chain, "archive_member": member})


# Exact executable unconditional S-class and Selmer sources and small inputs.
for name in ("w_class_certificate.py", "w_descent.py", "unit_lattice.py", "w-class.json"):
    extract("three_classes", name, "selmer/source/"+name)
for name in ("selmer.gp", "ell2descM.gp", "wdesc.json"):
    extract("working", "gaussian-quintic-rank-obstruction/em79/"+name, "selmer/source/"+name)
for name in ("Research.md", "README.md", "REGISTER-UPDATE.md", "replay.py"):
    extract("three_classes", name, "selmer/context/"+name)
for name in ("w-class.log", "w-desc.log", "driver-fields.log"):
    extract("three_classes", "receipts/"+name, "selmer/receipts/"+name)
for name in ("em80-unconditional-rank.log", "em80-odd-sclass.log", "odd-s-class-replay.json"):
    extract("earlier", "receipts/"+name, "selmer/receipts/"+name)
extract("earlier", "checks/EXPLICIT-SELMER.md", "selmer/context/EXPLICIT-SELMER.md")

# Preserve the full exact original basis verifier and every small file it reads.
for name in ("verify_full_basis.py", "selmer_quadrics.json", "mask2-point.json",
             "mask4-point.json", "odd-saturation.json", "full-basis.json",
             "independent-full-basis.json", "FULL-BASIS.md", "INDEPENDENT-AUDIT.md"):
    extract("latest", "basis/"+name, "local-reduction/source/"+name)

manifest = {"schema_version": 1, "purpose": "Exact compact sources for imported unconditional Selmer and local-reduction inputs",
            "extracted_file_count": len(members), "extracted_bytes": sum(x["size"] for x in members),
            "source_archive": top_step,
            "claims": {"source_bytes_preserved": True, "PARI_rebuild_performed_in_this_audit": False,
                       "historical_archives_and_binary_caches_included": False},
            "members": members}
OUTPUT.mkdir(parents=True, exist_ok=True)
(OUTPUT / "PROVENANCE.json").write_text(json.dumps(manifest, indent=2)+"\n")
print(json.dumps({"files": len(members), "source_bytes": sum(x["size"] for x in members),
                  "source_archive_sha256": top_step["sha256"]}, indent=2))
