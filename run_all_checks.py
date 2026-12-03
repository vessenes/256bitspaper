#!/usr/bin/env python3
"""Run all independent verification scripts for the secp256k1 paper audit."""
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent
SCRIPTS = sorted((ROOT / "scripts").glob("*.py"))

failed = []
for script in SCRIPTS:
    print("=" * 72)
    print(f"RUNNING: {script.name}")
    print("=" * 72)
    proc = subprocess.run([sys.executable, str(script)], check=False)
    if proc.returncode != 0:
        failed.append(script.name)
    print()

print("=" * 72)
if failed:
    print(f"FAILED ({len(failed)}/{len(SCRIPTS)}): {', '.join(failed)}")
    sys.exit(1)
else:
    print(f"ALL {len(SCRIPTS)}/{len(SCRIPTS)} VERIFICATION SCRIPTS PASSED.")
