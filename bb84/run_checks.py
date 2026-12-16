"""Replay the arithmetic checks without external libraries."""
from pathlib import Path
import subprocess,sys
if not __debug__:
    raise RuntimeError("Enable assertions")
for file in ["verify","independent","dual","mixed","checkmixed","obstruction","paths"]:
    result=subprocess.run([sys.executable,"-I",str(Path(__file__).with_name(file+".py"))],capture_output=True,text=True)
    if result.returncode:
        raise RuntimeError(file+" failed\n"+result.stderr)
    print(file, result.stdout.strip().splitlines()[0] if file!="paths" else "passed",flush=True)
print("All arithmetic checks passed.")
