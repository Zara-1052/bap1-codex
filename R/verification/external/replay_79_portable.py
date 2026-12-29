"""Original local verification with every omission and assignment retained in a new directory."""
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

import check
import regions
tables=[]
def record(mode,arm,key,obs,same,covered):
    e,a,sex=key
    columns=[k+"_"+j for k in ["total","mc","hmc"] for j in
              ["P12_ctrl","P12_mut","adult_ctrl","adult_mut","P12","adult","interaction"]]
    columns+=[k+"_d_"+v for v in ("mean","slope") for k in ("T","M","H","EM")]
    x=pd.DataFrame(np.column_stack([obs,same]),columns=columns)
    tables.append(x.assign(mode=mode,arm=arm,early=e,adult=a,sex=sex,omit=range(20),
                     sites=covered[0],windows=covered[1],mass=covered[2]))
def capture(separate,gaps,assay):
    np.savez_compressed(dest/'source.npz',separate=np.stack(separate),gaps=np.stack(gaps),assay=np.stack(assay))
source=inspect.getsource(check.verify)
at='                fit[mode,arm,key]=evaluate(x[idx],joined[idx],chrom[idx],weights)'
assert source.count(at)==1
source=source.replace(at,at+'\n                record(mode,arm,key,observed[mode,arm,key],fit[mode,arm,key],covered[mode,arm,key])')
source=source.replace('    def changes(arr):','    capture(separate,gaps,assay)\n    def changes(arr):')
ns=dict(vars(check),record=record,capture=capture)
exec(compile(source,'replay_local_check.py','exec'),ns)
verified=ns['verify']()
assert len(verified)==17
manifest=[check.sha(k)+'  '+str(k.relative_to(root)) for k in verified]
assert manifest==(old/'inputs.sha256').read_text().splitlines()
pd.concat(tables,ignore_index=True).to_parquet(dest/'portable.parquet',index=False)
regions.OUTPUT=dest/'regions'
regions.export()
regions.verify()
