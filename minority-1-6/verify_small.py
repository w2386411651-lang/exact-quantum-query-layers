"""Verify finite steps in the two and three minority addendum."""
from pathlib import Path
import json
import subprocess
import sys

def run(name):
    return subprocess.check_output([sys.executable, "-I", "-B", "-X", "utf8", name+".py"],
                                    cwd=Path(__file__).resolve().parent, encoding="utf8")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert "tested 65 divisible 0" in run("two")
    assert run("three").strip().splitlines()==[
        "Constant comparisons: 10","d values: 599","Last d with candidates: 33",
        "Pairs: 642","Sign tests: 2741","Unresolved: 0"]
    assert json.loads(run("boundary"))=={
        "short":[{"raw":1171,"grid":5,"derivative":1}, [[4,[-3,0,3],[-2,2]]]],
        "boundary":[[3,1,"limit"],[3,2,"at 2"],[4,1,"limit"],[4,2,3,4],
                    [5,2,6,7],[5,3,"at 2"],[6,4,"at 2"]]}
    print("All three addendum checks passed. Analytic lemmas require separate review.")
