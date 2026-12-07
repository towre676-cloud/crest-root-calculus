# Replay of the eighteen restored curve–field lists

All four published campaigns that contributed the eighteen rows between census counts 991 and 1,009 were run again, starting each campaign in an empty directory. Only its Python and shell source files were copied in. The first operation in each campaign recomputed the elliptic rank witnesses and formal logarithm bases. The four output lists reproduce the archived files byte for byte. The eighteen seed–field pairs are distinct. Each has 23 affine points and one point at infinity, giving 414 affine points and 18 points at infinity across the rows.

| Pass | Terminal prime or construction | Rows | SHA-256 of the regenerated point lists |
|---|---|---:|---|
| IV | 83 | 5 | `fde5dac54e016f0b350695c60d7322c695901cb2f87a6606b06d9ed9ffa91194` |
| V | 41 | 5 | `ae9c69ba1524ab9ffee3a01276387d9d8bd70eea190436196d643602269b2a11` |
| VI | Automated reflection systems, reciprocal transport, and the prime 127 sieve | 6 | `70b4b341c171dd01c138705c114e98db4b14e7c017da11b935fbc3b7c6c7197b` |
| VII | Invariant coordinates and the prime 113 sieve | 2 | `77bccf85f2864ff544c5c29f363507c7a9d0d6b62d433f41e8e6d3e5eac03a5d` |

The comparison covers **60 regenerated JSON outputs**. Fifty files match byte for byte. In eight cover files the elapsed time differs. Two Pass VI height files add an explanatory method label to five local content entries apiece. Removing just those named elapsed-time fields or labels gives equality of the complete corresponding JSON objects. As a further check, a fresh height evaluator was initialized separately for each of the three reflected paths to recompute its local contents without using the reflection cache. The directly computed patterns agree at all 18 places across these three paths. The right-hand sides, branch residues, survivors, derivatives and unresolved sets agree as well. The verifier checks the precise permitted differences and fails on any other discrepancy.

These runs regenerate the arithmetic witnesses behind the archived proofs with the archived implementations. Their conclusions still use the published height, descent and local isolation theorems. The replay confirms the existing 18 rows, with zero increment to the census. The two field extensions beyond the 1,248-row menu remain separate.

From this directory run the following command with Python 3.10 or newer and Bash on the path. The four campaigns use standard-library Python. A serial run is available with `--jobs 1`.

```sh
python replay_recovered.py
```

[Per-file comparisons, seed–field pairs and hashes](recovered_replay.json) · [Reproduction program](replay_recovered.py)
