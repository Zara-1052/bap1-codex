"""Capture original tile model inputs separately for comparison with the R designs.
Run from research/R in astra with serial BLAS and PYTHONDONTWRITEBYTECODE=1.
Do not execute a workflow entry point. Suppress both TSV writes in load().
"""
import os,sys,warnings
from pathlib import Path
import numpy as np
import pandas as pd
root = Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=str(root.parent/"work"),REPOS=str(root.parent/"repos"))
sys.dont_write_bytecode = True
sys.path[0:0] = [str(root/"investigations/local_rna"),str(root/"code/core")]
import common
def skip_table(df,path,**kwargs):
    assert path.name in ("tile_context.tsv.gz","tile_normalization.tsv")
    print("Read-only check, suppressed",path.name,flush=True)
common.write = skip_table
from tile_balance import design, LogisticRegression, StandardScaler
from tile_summary import load, subsets
warnings.filterwarnings("ignore",category=FutureWarning)
dest = Path("verification/rna/reference_18")
dest.mkdir(exist_ok=False)
windows,meta,arr,*_ = load()
sf = meta.size_factor.to_numpy()
sets = subsets(windows)
records = []

# Save each distinct input matrix before fitting, plus the numerical result.
def capture(idx,target,split,direction,label,ref,spec,pair):
    fixed,X = design(windows.iloc[idx],arr,idx,sf,split,
                     'add_control_RNA' if spec=='arithmetic_RNA' else spec,2*pair)
    if spec=='arithmetic_RNA':
        ctrl = np.arange(0,14,2)
        ctrl = ctrl[ctrl!=2*pair]
        for key in ['frag','core1000','flank','plus_frag','minus_frag','junction']:
            fixed['raw_'+key]=(arr[key][idx,:][:,ctrl]/sf[ctrl]).mean(axis=1)
        X = StandardScaler().fit_transform(fixed)
    model = LogisticRegression(C=10,max_iter=1000 if spec=='arithmetic_RNA' else 500,solver='lbfgs').fit(X,target)
    weight = np.where(target,1-model.predict_proba(X)[:,1],model.predict_proba(X)[:,1])
    file = "%04d.npz" % len(records)
    # Preserve full standardized inputs and raw columns in the conditioning-sensitive stratum.
    detail = dict(raw=fixed.to_numpy(float)) if label == 'distal_intergenic_2kb' else {}
    np.savez_compressed(dest/file,idx=idx,y=target,X=X,names=np.array(fixed.columns,dtype=str),
        coefficient=np.r_[model.coef_.ravel(),model.intercept_],weight=weight,**detail)
    records.append(dict(file=file,split=split,direction=direction,subset=label,ref=ref,design=spec,pair=pair+1,
                        n=len(idx),p=X.shape[1],iterations=model.n_iter_[0]))

for split in ('11','22'):
    for direction in ('gain','loss'):
        screen=windows[direction+split]
        for label in ('distal','distal_outside_ring','distal_intergenic_2kb','distal_unique_intron'):
            for ref in ('neither','k4_alone','ring_alone'):
                if ref!='neither' and (split!='11' or label not in ('distal','distal_outside_ring')): continue
                idx=np.flatnonzero(screen & sets[label] & (windows.flag_both | windows['flag_'+ref]))
                y=windows.flag_both.to_numpy()[idx]
                if min(y.sum(),(~y).sum()) < 15: continue
                for spec in ('fixed_context','add_chromatin','add_control_RNA','arithmetic_RNA'):
                    if spec=='arithmetic_RNA' and (label!='distal_outside_ring' or ref!='neither'): continue
                    for i in range(7 if spec.endswith('RNA') else 1):
                        capture(idx,y,split,direction,label,ref,spec,i)
            print(split,direction,label,len(records),flush=True)
        for label in ('all','distal_outside_ring'):
            idx=np.flatnonzero(screen & sets[label])
            y=windows.flag_ac_loss.to_numpy()[idx]
            for i in range(7):capture(idx,y,split,direction,label,'no_ac_loss','add_control_RNA',i)
pd.DataFrame(records).to_csv(dest/'models.tsv',sep='\t',index=False)
print(len(records),"models, total",sum(r['n']*r['p'] for r in records),"design cells",flush=True)
