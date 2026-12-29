"""Capture fitted memberships, ordered sample inputs and unrounded estimates for both assays."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/evoc_strands"
sys.path[:0]=[str(study),str(root/'code/core')]

import inspect
import verify
import primary as em
import chemistry as ev
dest=Path('verification/external/iterations/58/fits')
dest.mkdir(parents=True,exist_ok=True)
def selected(limit):
    return hashlib.sha256(np.flatnonzero(limit).astype('<i4').tobytes()).hexdigest()
def output(frame,file,**kwargs):
    assert file.parent==dest
    frame.to_parquet(dest/(file.name.split('.')[0]+'.parquet'),index=False)
def capture(function,changes,overrides):
    code=inspect.getsource(function)
    for prior,updated in changes:
        assert code.count(prior)==1
        code=code.replace(prior,updated)
    namespace=dict(function.__globals__)
    namespace.update(selected=selected,write=output,**overrides)
    exec(compile(code,'replay_'+function.__name__+'.py','exec'),namespace)
    return namespace[function.__name__]
em_proj=capture(em.projection,[('rows.append(hd)','hd["membership"]=selected(take)\n                    rows.append(hd)')],dict(TAB=dest))
frame,v,n,percent=em.decode()
np.save(dest/'design.npy',em.matrix(frame))
save_em=capture(em.summarize,[],dict(TAB=dest))
save_em(em_proj(frame,v,n,percent))
ev_fit=capture(ev.estimate,[('row=dict(group=group','row=dict(membership=selected(sel),group=group')],dict(OUTPUT=dest))
ev_summary=capture(ev.assemble,[],dict(OUTPUT=dest))
ev_summary(ev_fit(*verify.extract()))
for file,study_name in [('omissions.npz','em_strands'),('chromosome_fits.npz','evoc_strands')]:
    with np.load(root/'investigations'/study_name/'results'/file) as old,np.load(dest/file) as now:
        assert old.files==now.files
        for field in old.files:
            np.testing.assert_array_equal(old[field],now[field])
            print(study_name,field,old[field].shape,'identical')
