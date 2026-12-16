"""Reproduce three checks in temporary directories using only Python 3."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import json

here = Path(__file__).resolve().parent.parent
names = ['odd_small','odd_weights','supplement/check']
for name in names:
    with TemporaryDirectory() as td:
        source = here/(name+'.py')
        target = Path(td)/source.name
        target.write_bytes(source.read_bytes())
        print('checking',name,flush=True)
        out = subprocess.check_output([sys.executable,'-I','-B','-X','utf8',str(target)],cwd=td)
        expected = json.loads((here/(name+'_results.json')).read_bytes())
        if json.loads(out) != expected:
            raise ValueError(name)
print('Verified',len(names),'arithmetic checks of the one-gap draft.')
