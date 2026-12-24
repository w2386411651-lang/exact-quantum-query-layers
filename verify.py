"""Run the public checks from an unchanged source tree."""
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    lines = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for entry in lines:
        expected, name = entry.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Digest mismatch for {name}")
    print(f"Verified {len(lines)} file digests.", flush=True)
    for replay in [
        "quantum_even_20261213/replay.py",
        "quantum_even_20261213/supplement/replay.py",
        "quantum_twogap_20261213/replay.py",
        "quantum_threegap_20261213/replay.py",
        "quantum_fourgap_20261213/replay.py",
        "quantum_long_20261224/replay.py",
        "fixed-minority/verify.py",
        "linear-layers/verify.py",
    ]:
        print(f"Running {replay}", flush=True)
        subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", replay],
                       cwd=ROOT, check=True)
    print("All eight replays passed.")
