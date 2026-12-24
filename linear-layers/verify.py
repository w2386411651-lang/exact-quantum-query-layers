"""Replay finite claims and selected identities. The analytic proofs require review."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
import re
import subprocess
import sys

BASE = Path(__file__).resolve().parent
JSON_JOBS = {
    "operator/check.py": "checks.json",
    "operator/verify_rotation.py": "rotation-checks.json",
    "phase/check.py": "checks.json",
    "thirteen/check.py": "checks.json",
    "audit/four.py": "checks.json",
    "reflection/check.py": "checks.json",
}
TEXT_JOBS = {
    "arithmetic/check.py": """d 2 500 blocks 499
largest H (283, 5795840)
finite pairs 15830
integer c tests 47141
unresolved 0""",
    "arithmetic/constants.py": "\n".join(key+" OK" for key in (
        "outer","inner","short","factorial","pair","middle","base","long lower","long upper")),
    "reflection/large_check.py": "Verified 11 constant comparisons using integers and rational numbers.",
    "phase/constants.py": "Linear threshold constants verified.",
}

def run(name, *args):
    f = BASE / name
    cmd = [sys.executable, "-I", "-B", "-X", "utf8", f.name, *map(str,args)]
    out = subprocess.check_output(cmd, cwd=f.parent, encoding="utf8").strip()
    if name in JSON_JOBS:
        expected = json.loads(f.with_name(JSON_JOBS[name]).read_text("utf8"))
        assert json.loads(out)==expected, name
    elif name in TEXT_JOBS:
        assert out==TEXT_JOBS[name], (name,out)
    else:
        assert name=="arithmetic/extend.py"
        rows = re.findall(r"v (\d) range (\d+) (\d+) max \(H,d\) \((\d+), (\d+)\) finite (\d+) square checks (\d+) unresolved 0",out)
        result = [tuple(map(int,r)) for r in rows]
        assert len(result)==2 and [r[:3] for r in result]==[(v,*args) for v in (5,6)],out
        return result
    return []

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    manifest = BASE/"SHA256.json"
    if manifest.exists():
        for name,digest in json.loads(manifest.read_text("utf8")).items():
            assert sha256((BASE/name).read_bytes()).hexdigest()==digest,name
    stats = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        tasks = {pool.submit(run,f):f for f in [*JSON_JOBS,*TEXT_JOBS]}
        for lo in range(2,2001,250):
            hi = min(lo+249,2000)
            tasks[pool.submit(run,"arithmetic/extend.py",lo,hi)] = f"v=5,6 d={lo}..{hi}"
        for job in as_completed(tasks):
            stats.extend(job.result())
            print("PASS",tasks[job],flush=True)
    for v,expected in [(5,((635699200,1552),49124,14477)),(6,((361676800,1766),240555,21964))]:
        rows = [r for r in stats if r[0]==v]
        assert sorted(d for r in rows for d in range(r[1],r[2]+1))==list(range(2,2001))
        score = max(r[3:5] for r in rows),sum(r[5] for r in rows),sum(r[6] for r in rows)
        assert score==expected,(v,score)
        print("v",v,"max (H,d), pairs, square checks",score)
    print("Eleven checks passed. Review the analytic arguments separately.")
