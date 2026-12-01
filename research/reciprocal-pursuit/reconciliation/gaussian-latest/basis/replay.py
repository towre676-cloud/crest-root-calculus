"""Replay the exact rank and full-index verifiers."""
from pathlib import Path
import subprocess,sys
here=Path(__file__).resolve().parent
for script in ("verify_rank_three.py","verify_full_basis.py"):
    subprocess.run([sys.executable,str(here/script),str(here)],check=True)
