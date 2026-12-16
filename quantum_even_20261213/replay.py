"""Recompute the new arithmetic certificates in isolation, preserving checked files."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import json

here = Path(__file__).resolve().parent
checks = [
    ('test_all','test_all_results',False),
    ('test_dual','test_dual_results',False),
    ('multi/check_sufficiency','multi/audit_results',True),
    ('variation/check','variation/check',True),
    ('partial/check_repeated','partial/check_repeated_results',False),
]
for name, ref, file_output in checks:
    with TemporaryDirectory() as td:
        source = here/(name+'.py')
        target = Path(td)/source.name
        target.write_bytes(source.read_bytes())
        print('checking',name,flush=True)
        flags = ['-I']
        s = subprocess.check_output([sys.executable,*flags,'-B','-X','utf8',str(target)],cwd=td)
        if file_output:
            s=(Path(td)/Path(ref+'.json').name).read_bytes()
        expected=json.loads((here/(ref+'.json')).read_bytes())
        if json.loads(s)!=expected:
            raise ValueError(name)
print('Verified',len(checks),'certificates. No hardware or external review is implied.')
