"""Recheck the endpoint constants and the arithmetic for three minority layers."""
from pathlib import Path
import json
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
if __name__=='__main__':
    if not __debug__: raise SystemExit('Keep assertions enabled.')
    for script,record in [('long_check.py','long_checks.json'),('three/check.py','three/checks.json')]:
        actual=subprocess.check_output([sys.executable,'-I','-B','-X','utf8',script],cwd=ROOT)
        if json.loads(actual)!=json.loads((ROOT/record).read_bytes()):
            raise ValueError('Archived result mismatch: '+script)
        print('Reproduced '+record)
