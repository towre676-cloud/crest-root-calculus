# Compact imported arithmetic inputs

This folder preserves the exact small source files needed for the two remaining imported inputs in the independent Gaussian full-basis audit:

1. The unconditional Selmer upper bound three, including the odd S-class proof.
2. Minimality and Tamagawa number one at the places above 2, 19, and 151.

It contains **27 byte-identical extracted files, totalling 112,522 bytes**, plus provenance and this compact verification wrapper. No nested archives or binary number-field caches are included. The original arithmetic has not been reconstructed during this extraction.

## Contents

| Directory | Contents and role |
|---|---|
| `selmer/source` | Complete executable S-class and descent modules, both GP dependencies, exact field/model input, and archived S-class certificate |
| `selmer/context` | Original proof in `Research.md`, contextual notes, and original orchestration script; the contextual script covers additional historical stages outside this compact extraction |
| `selmer/receipts` | Exact archived S-class, upper-rank, and field-stage logs |
| `local-reduction/source` | Original full-basis verifier, every small data file it reads, both recorded outputs, and complete proof/audit notes |

The local verifier is preserved in full rather than excerpted. It also repeats the exact height and odd-saturation calculations, which were independently reconstructed without PARI in the new audit. It expects the separately checked rank and two-independence input, as its output key explicitly states.

## Source and provenance

The recovered outer archive is `Gaussian-quintic-rank-torsors-and-termination.zip` with SHA-256

```text
58f82d21e54ee9e9b916af19c93aad2285f1c26927234f4b25ba0db74e0c8dcc
```

`PROVENANCE.json` records the exact size and SHA-256 of each extracted member, its full member path, and the size and SHA-256 of every enclosing ZIP in its archive chain. Extraction preserved bytes, including line endings and terminal newlines. `SHA256SUMS` additionally checks all files in this compact folder other than itself.

The deepest chain, needed only to explain provenance rather than to run the compact replay, is:

```text
Gaussian-quintic-rank-torsors-and-termination.zip
  prior/Gaussian-quintic-complete-replay.zip
    inputs/Gaussian-quintic-proof-and-replays.zip
      inputs/Mordell-Proofs-and-Replay.zip
        prior/Gaussian-Quintic-Three-Classes-Replay.zip
          inputs/gaussian-quintic-em74-77-complete.zip
            gaussian-quintic-rank-obstruction/em79/
```

The individual unconditional S-class proof and Python modules come from the three-classes stage. Only the three small GP/model dependencies come from the final deeper archive. The local reduction/basis files come directly from the outer archive's `basis/` directory.

## Lightweight verification

Run from this directory:

```sh
python3 -B verify_imported_inputs.py
```

This verifies member hashes, the bundle manifest, Python syntax, exact agreement of the field/model used by both imported inputs, and the expected shape of the archived local rows. It does **not** turn an archived local calculation into a fresh one.

## Optional full reconstruction

With Python and PARI/cypari2 installed:

```sh
python3 -B verify_imported_inputs.py --rebuild
```

The original recorded reconstruction used PARI 2.17.2. The S-class programs allocate up to 1.5 GB of PARI memory and may require sustained computation. The wrapper first reruns `w_class_certificate.py`, then passes its newly generated output to `w_descent.py`, and finally reruns the original `verify_full_basis.py` against its explicit data directory. Temporary generated data are removed afterward. The source files and archived receipts are unchanged.

The unconditional proof is in `selmer/context/Research.md`, Sections 4–5. It certifies the class number and units of the degree-fifteen field H, proves oddness of the relevant S-class group of H(i), and verifies a full 72-dimensional S-unit squareclass basis. The proof does not assume certification of the full degree-thirty class group. The original context documents preserve the status of other questions at the time they were written; the newer full-basis result is discussed in the enclosing audit.

The complete fifteen-point census has additional inherited global partition and local-graph inputs. This compact folder supports the two specified full-basis dependencies; it does not claim to replace the entire historical census archive.
