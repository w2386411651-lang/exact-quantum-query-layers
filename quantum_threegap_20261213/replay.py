"""Recheck the three-gap manuscript. Python 3.12 standard library only."""
import sys
import subprocess
import json
import runpy
from pathlib import Path

ROOT=Path(__file__).resolve().parent
CENTRAL=ROOT/'central'
def run_checks():
    summary={}
    for name in ['exhaust','branches','interval_check','recheck','controls']:
        print('checking',name,flush=True)
        cmd="import sys,runpy;sys.path.insert(0,sys.argv[1]);runpy.run_path(sys.argv[2],run_name='__main__')"
        out=subprocess.check_output([sys.executable,'-I','-B','-X','utf8','-c',
                                     cmd,str(CENTRAL),name+'.py'],cwd=CENTRAL)
        summary[name]=json.loads(out)
    return summary

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    expected=json.loads((CENTRAL/'verified.json').read_bytes())
    if run_checks()!=expected:raise ArithmeticError('three-gap check mismatch')
    print('All uniform inequalities, coverage checks and controls verified.',flush=True)
    runpy.run_path(str(ROOT/'small_check.py'))['check'](ROOT)
    print('Three-gap replay complete.',flush=True)
