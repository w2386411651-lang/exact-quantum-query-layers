"""Replay the arithmetic checks in isolation using Python 3.12, standard library."""
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent
JOBS = ("eleven", "odd", "edge", "diophantine", "minority", "v4tail", "return", "strip")


def check(name):
    directory = BASE / name
    expected = json.loads((directory / ("results.json" if name == "return" else "checks.json")).read_text("utf8"))
    cmd = [sys.executable, "-I", "-B", "-X", "utf8", "check.py"]
    actual = json.loads(subprocess.check_output(cmd, cwd=directory))
    if actual != expected:
        raise ValueError(f"Arithmetic replay differs from {name}/checks.json")
    return name, actual


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = {}
        for job in as_completed([pool.submit(check, n) for n in JOBS]):
            name, rec = job.result()
            results[name] = rec
            print("PASS", name, flush=True)
    counts = results["eleven"]["totals"]
    assert counts["endpoint_tables"] == 290_792_922_251
    assert counts["minority_sets"] == 15_635_711
    assert counts["stationary"] == len(results["eleven"]["rejected"]) == 4
    print("Eight arithmetic replays passed. Review the analytic arguments separately.")
