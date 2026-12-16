"""Recompute the two-gap review checks under a temporary directory."""
from pathlib import Path
import sys
import json
from tempfile import TemporaryDirectory
from subprocess import check_output

here=Path(__file__).resolve().parent
old=here.parent/'quantum_open_20261212'
flags=[sys.executable,'-I','-B','-X','utf8']

def same(payload,reference):
    if json.loads(payload)!=json.loads(reference.read_bytes()):
        raise ArithmeticError('replay mismatch for '+reference.name)
    print('verified',reference.name,flush=True)

with TemporaryDirectory() as td:
    work=Path(td)
    for src in ['certify.py','coverage.py','certificates.json','crosscheck.py']:
        (work/src).write_bytes((here/'interior'/src).read_bytes())
    for name in ['coverage','crosscheck']:
        print('checking',name,flush=True)
        cmd="import sys, runpy; sys.path.insert(0,sys.argv[1]); runpy.run_path(sys.argv[2],run_name='__main__')"
        out=check_output([*flags,'-c',cmd,str(work),name+'.py'],cwd=td)
        same(out,here/'interior'/(name+'_results.json'))
    print('checking the small grid',flush=True)
    (work/'sieve.py').write_bytes((here/'small'/'sieve.py').read_bytes())
    check_output([*flags,'sieve.py'],cwd=td)
    same((work/'sieve.json').read_bytes(),here/'small'/'sieve.json')
    print('checking the six-bit construction',flush=True)
    (work/'check_five.py').write_bytes((old/'check_five.py').read_bytes())
    cmd="import runpy,json; print(json.dumps(runpy.run_path('check_five.py')['certificate']()))"
    out=check_output([*flags,'-c',cmd],cwd=td)
    if json.loads(out)!=json.loads((old/'five_results.json').read_bytes())['six_bit']:
        raise ArithmeticError('six-bit algorithm mismatch')
    print('verified 64 inputs, 4096 ordered pairs, 264 opposite-label pairs in one orientation.')
print('All two-gap checks passed.')
