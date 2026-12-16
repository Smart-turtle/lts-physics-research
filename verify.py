"""Run the checks shipped with this research collection. No solver or network needed."""
from pathlib import Path
import argparse
import hashlib
import os
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
QUICK = {
    "mono-unstable": ["verify.py", "robust.py"],
    "bb84": ["run_checks.py"],
    "random-cluster": ["run18.py", "gluing.py", "twins.py"],
    "seven-bodies": ["positive.py", "negative.py"],
    "monostable": ["covariance.py", "arcproof.py", "faces19.py"],
    "triangular-lattice": ["spincheck.py", "check15.py", "local15.py", "edgecases.py"],
}
FULL = {
    **QUICK,
    "monostable": ["covariance.py", "run19.py"],
    "triangular-lattice": ["run21.py"],
    "quantum-entropy": ["run20.py"],
    "ququints": ["verify_all.py"],
    "periodic-clusters": ["verify.py"],
}

def integrity():
    paths = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        expected, name = line.split("  ", 1)
        target = ROOT / name
        if name in paths or not target.is_file() or ROOT not in target.resolve().parents:
            raise ValueError(f"Missing, duplicate or invalid path: {name}")
        paths.add(name)
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Data mismatch: {name}")
    wanted = {p.relative_to(ROOT).as_posix() for module in FULL
              for pattern in ("*.json", "*.npy", "*.npz")
              for p in (ROOT / module).rglob(pattern)}
    if not paths or wanted != paths:
        raise ValueError("Check the data-file list against SHA256SUMS")
    print(f"{len(paths)} data files match SHA256SUMS", flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("module", nargs="?", choices=list(FULL),
                        help="run the full checks for this module")
    parser.add_argument("--full", action="store_true", help="run every module")
    parser.add_argument("--data-only", action="store_true", help="only verify input hashes")
    args = parser.parse_args()
    if sum([bool(args.module), args.full, args.data_only]) > 1:
        parser.error("Choose only one of a module, --full or --data-only")
    if not __debug__:
        raise RuntimeError("Run without -O or PYTHONOPTIMIZE")
    integrity()
    if args.data_only:
        return
    env = dict(os.environ)
    for key in ("PYTHONHOME", "PYTHONSTARTUP", "PYTHONPATH", "PYTHONOPTIMIZE"):
        env.pop(key, None)
    env.update(PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    tasks = {args.module: FULL[args.module]} if args.module else (FULL if args.full else QUICK)
    start = time.perf_counter()
    for name, programs in tasks.items():
        for program in programs:
            print(f"\n--- {name}/{program}", flush=True)
            subprocess.run([sys.executable, "-B", program], cwd=ROOT/name, env=env, check=True)
    scope = "all modules" if args.full else ("selected full" if args.module else "quick subset")
    print(f"PASS ({scope}) in {time.perf_counter()-start:.1f}s. See each note for the analytic assumptions.")

if __name__ == "__main__":
    main()
