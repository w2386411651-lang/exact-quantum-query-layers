"""Recompute the four-gap certificates. Python 3.12, standard library only."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TESTS = ['central/recheck.py', 'central/coverage.py', 'length/far.py',
         'audit/interval_check.py', 'small/direct.py', 'small/sieve.py --quick',
         'strip/weights.py', 'strip/quintic.py', 'strip/crosscheck.py',
         'central/cross_tree.py', 'block/verify.py', 'length/crosscheck.py']

def one(name):
    result = subprocess.run([sys.executable,'-I','-B','-X','utf8',*name.split()],
                            cwd=ROOT, stdout=subprocess.PIPE, check=True)
    return json.loads(result.stdout)

def run():
    if not __debug__:raise RuntimeError('leave assertions enabled')
    with ThreadPoolExecutor(max_workers=3) as group:
        reports = dict(zip(TESTS, group.map(one,TESTS), strict=True))
    central = reports['central/coverage.py']['stats']
    far = reports['length/far.py']
    check = reports['central/recheck.py']
    assert central['far']==far['geometries']
    assert sum(central[s] for s in ['split certificates','geometry certificates'])+far['separators']==check['identical forms']
    assert central['negative coefficients']+far['negative_coefficients']==check['identical negative coefficients']
    size=reports['small/sieve.py --quick']['totals']
    assert all(size[k]==v for k,v in reports['small/direct.py']['totals'].items())
    return reports

if __name__=='__main__':
    verified=run()
    if sys.argv[1:]==['--json']:
        print(json.dumps(verified,indent=2))
    else:
        if verified!=json.loads((ROOT/'verified.json').read_bytes()):
            raise ValueError('Mismatch with the archived check report')
        print('Four missing layers. All twelve computations matched the archived results.')
        print(json.dumps(verified['central/recheck.py']))
