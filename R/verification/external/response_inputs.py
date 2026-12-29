"""Isolated access to the original design before within-window projection.
The R verifier calls these functions for one chromosome at a time. No
original output is overwritten and no temporary path is needed afterwards.
"""
from pathlib import Path
import sys
import shutil
import subprocess
sys.path.insert(0,str(Path.cwd()/"verification/external"))
from nano_replay import isolated, work, use_copy

def load_designs():
    global old, later, d, profile, np
    modules=("summarize","tails","phenotype","response_summary","response_followup")
    for historical in (True,False):
        root,env=isolated(modules,("age_sites.tsv",),("phenotype",) if historical else ())
        shutil.copyfile(work/"scratch/nanopore/age_sites.npz",root/"age_sites.npz")
        x=subprocess.run([sys.executable,"-B","phenotype.py","validate"],cwd=root,env=env,
                      capture_output=True,text=True)
        print("historical",historical,"exit",x.returncode,x.stdout,x.stderr[:650],flush=True)
        assert x.returncode==0
        assert ("SingularMatrixWarning" in x.stderr)==historical
    use_copy(root,env)
    import numpy as np
    import phenotype as old
    import response_followup as later
    d=old.tails.get()
    profile=old.profiles()
    return list(later.FIELDS)

def site_ids():
    idx=np.flatnonzero(d["groups"]["gain","11"])
    first=idx[old.reduced(np.arange(250),d["region"][idx])]
    common=np.argsort(np.bincount(d["words"][idx]))[-96:]
    use=np.flatnonzero(np.isin(d["words"][idx],common))
    use=old.reduced(use,d["region"][idx])[:480]
    last=idx[old.reduced(use,d["region"][idx])]
    return np.r_[first,last].astype("i4")+1

def chromosome(i):
    global idx, ext, more, strict
    idx=np.flatnonzero(d["chrom"]==i)
    ext=old.score_external(d,idx,profile)
    more=later.extra(d,idx,profile)
    strict=old.strict_mask(d,profile)[idx]
    return {"rows":idx.astype("i4")+1,"word":d["words"][idx],"tile":d["region"][idx].astype("i4"),
            "strict":strict}

def design(split):
    raw=old.matrix(d,idx,split,ext)
    memberships=[]
    for group in old.SETS:
        for condition in (False,True):
            test=d["groups"][group,split][idx]
            if condition: test=test & strict
            j=old.reduced(np.flatnonzero(test),d["region"][idx])
            mask=np.zeros(len(idx),dtype=bool)
            mask[j]=True
            memberships.append(mask)
    return {"values":np.column_stack((raw,more)), "include":np.column_stack(memberships)}
