"""Recompute the finite odd-grid cases without changing the saved results."""
import json,sys,subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

def check(here):
    expected=(here/'small'/'sieve.json').read_bytes()
    with TemporaryDirectory() as temp:
        work=Path(temp)
        (work/'sieve.py').write_bytes((here/'small'/'sieve.py').read_bytes())
        subprocess.run([sys.executable,'-I','-B','-X','utf8','sieve.py'],cwd=temp,check=True)
        data=json.loads((work/'sieve.json').read_bytes())
    if data!=json.loads(expected) or any(r['remaining'] for r in data):
        raise ArithmeticError("small-case data mismatch or an unresolved case")
    if [r['m'] for r in data]!=list(range(2,15)):
        raise ArithmeticError("incomplete range")
    print('Rechecked every gap triple from m=2 through 14.')
if __name__=='__main__':check(Path(__file__).resolve().parent)
