"""Recover the first crossed-history version using the log digest.
Only the release that followed it included the PC minus other contrast.
All writes go to the fresh verification destination.
"""
import hashlib,sys,os
from pathlib import Path
root=Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
                  REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'))
study=root/'investigations/tet_reference'
sys.path[:0]=[str(study/'code'),str(root/'code/core')]
dst=Path("verification/external/iterations/72_crossed")
dst.mkdir(parents=True,exist_ok=True)
source=(study/'code/crossed.py').read_text()
old=''.join(line for line in source.splitlines(True) if "pc_minus_gc" not in line)
digest=hashlib.sha256(old.encode()).hexdigest()
print('Recovered version',digest)
assert digest==(study/'logs/crossed.log').read_text().splitlines()[3].split()[0]
(dst/'crossed.source.txt').write_text(old)
sandbox=old.replace("write(out,O/'crossed.tsv')","write(out,dst/'crossed.tsv')")
assert "O/'crossed.tsv'" not in sandbox and sandbox.count('write(')==1
exec(compile(sandbox,'crossed_replay.py','exec'),dict(__name__='__main__',dst=dst))
