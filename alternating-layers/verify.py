"""Run finite arithmetic checks in isolated subprocesses and compare the report."""
from pathlib import Path
import subprocess
import sys
import json

BASE=Path(__file__).resolve().parent
def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    stats={}
    for name in ('check','crosscheck','six'):
        output=subprocess.check_output([sys.executable,'-I','-B','-X','utf8',
                    str(BASE/'alternating'/(name+'.py'))],cwd=BASE)
        stats[name]=json.loads(output)
    return stats

if __name__=='__main__':
    result=run()
    print(json.dumps(result,sort_keys=True,indent=2))
    if result!=json.loads((BASE/'verified.json').read_bytes()):
        raise ValueError('Unexpected audit result')
    print("Finite checks passed. The general proof requires mathematical review.")
