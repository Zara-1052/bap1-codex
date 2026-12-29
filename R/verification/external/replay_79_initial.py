"""Restore the exact logged unsorted verifier and run it on the isolated tables."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,os,hashlib,inspect
root=Path('..').resolve()
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
os.environ.update(RESEARCH=str(root),WORK=str(work))
old=root/'verification'
study=root/'reviews/audit_primary'
sys.path[:0]=[str(study),str(old)]
dest=Path("verification/external/iterations/79")
dest.mkdir(parents=True,exist_ok=True)

code=(study/'verify.py').read_text()
code=code[:code.index('def ambiguity_example')]+code[code.index('def verify():'):]
code=code.replace('    ambiguity_example()\n','').replace('from unknown import bounds\n','').replace('.sort_index()','')
key=hashlib.sha256(code.encode()).hexdigest()
assert key+' verify.py' in (study/'verify_initial.log').read_text().splitlines()
path=dest/'verify_initial.py'
path.write_text(code)
assert '.write' not in code and 'save(' not in code
for file in study.glob("*.tsv"):
    assert file.read_bytes()==(dest/file.name).read_bytes()
print(key,'original source and every consumed table verified')
ns=dict(__file__=str(path.resolve()),__name__='__main__')
exec(compile(code,str(path),'exec'),ns)
