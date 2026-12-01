from pathlib import Path
import subprocess, sys
root=Path(__file__).resolve().parent
if not __debug__: raise SystemExit("Assertions must be enabled")
for relative in ["dickson_points/verify_dickson_fields.py","prym_heights/verify_dickson_pryms.py"]:
    script=root/relative
    subprocess.run([sys.executable,"-B","-E",str(script)],cwd=script.parent,check=True)
