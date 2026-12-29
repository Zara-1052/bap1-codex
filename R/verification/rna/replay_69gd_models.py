# verification/rna/replay_69gd_models.py
# From research/R in astra. Isolate all output under iterations/granule.
# The inserted statements record memberships and numerical inputs before
# estimates are rounded. Preserve calculation order and all reductions.
import gzip
import hashlib
import inspect
import os
from pathlib import Path
import sys
import numpy as np
import pandas as pd

research=Path.cwd().parent
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
os.environ.update(RESEARCH=str(research),WORK=str(work),REPOS=str(work.parent/'repos'))
source=research/'investigations/granule_dna'
sys.path[:0]=[str(source),str(research/'code/core')]
import compare as comp
import neighbors as near
root=Path('verification/rna/iterations/granule')
counts=Path(os.getenv("GRANULE_COUNTS_REPLAY",root/'aggregation'))
comp.TAB=counts/'results'
comp.KEEP=counts
out=Path(os.getenv('GRANULE_MODELS_REPLAY',root/'models'))
out.mkdir(exist_ok=False,parents=True)
near.TAB=out
assert comp.hash_file(source/'compare.py')=='f7f03ed0440903c24260039b8f33d8ff86224c89cddc9fa18aadfd6632b4f828'
assert comp.hash_file(source/'neighbors.py')=='ab3d91475b93496d2183f2f8812e08f37421e75cdf89e4fb2ad1e5bc0fc37c5d'

def record_used(meta,ids):
    sha=hashlib.sha256(ids.astype('<i4').tobytes()).hexdigest()
    choices.append(dict(**meta,ordered_sha=sha))
def fingerprint(x):
    numeric=np.nan_to_num(x.astype('<f8'),nan=-1.)
    return hashlib.sha256(numeric.tobytes(order='F')).hexdigest()
def measurement(x,rules,v,n,r):
    if phase=='all' and mode=='main':
        np.savez_compressed(out/'design.npz',x=x,**rules,labels=near.pref.load()[2][0])
    rates.append(dict(phase=phase,mode=mode,measured=fingerprint(v),depth=fingerprint(n),
                      reference=fingerprint(r),missing=np.isnan(v).sum()))
def store_fit(matrices):
    fits.append(matrices)
    fit_keys.append(dict(choices[-1]))
def store_jackknife(lookup):
    keys=[]
    data=[]
    for key,values in lookup.items():
        for split in comp.SPLITS:
            if split in values:
                keys.append(dict(zip(comp.KEY+['stage'],key),split=split))
                data.append(values[split])
    comp.write(pd.DataFrame(keys),dest/f'{mode}_keys.tsv.gz')
    np.savez_compressed(dest/f'{mode}_jackknife.npz',omissions=np.stack(data),moments=np.stack(fits))
    comp.write(pd.DataFrame(fit_keys),dest/f'{mode}_fits.tsv.gz')
def record_neighbor(spec,name,split,ids):
    neighbor_ids.append(dict(rule=spec,group=name,split=split,
      ordered_sha=hashlib.sha256(ids.astype('<i4').tobytes()).hexdigest()))
def neighbor_draws(terms):
    keys=[]
    rows=[]
    for (rule,group,method,term),values in terms.items():
        for split,obs in values.items():
            for j,endpoint in enumerate(near.OUTCOMES):
                keys.append(dict(rule=rule,group=group,method=method,term=term,split=split,endpoint=endpoint))
                rows.append(obs[:,j])
    comp.write(pd.DataFrame(keys),dest/'neighbor_keys.tsv.gz')
    np.savez_compressed(dest/'neighbor_jackknife.npz',omissions=np.stack(rows))

def capture(module,func,markers):
    text=inspect.getsource(func)
    for match,addition in markers:
        assert text.count(match)==1
        text=text.replace(match,match+'\n'+addition)
    exec(compile(text,'<'+module.__name__+' recording inputs>','exec'),vars(module))

comp.record_used=record_used
comp.measurement=measurement
comp.store_fit=store_fit
comp.store_jackknife=store_jackknife
near.record_neighbor=record_neighbor
near.neighbor_draws=neighbor_draws
capture(comp,comp.analyze,[('    x,rules=scores(a)','    measurement(x,rules,v,n,r)'),
                           ('        used=np.flatnonzero(ix)','        record_used(meta,used)'),
                           ('    result=[]','    store_jackknife(lookup)')])
capture(comp,comp.fit,[('    s=jack(np.stack([x[i:j].T@z[i:j] for i,j in zip(edges[:-1],edges[1:])]))',
                        '    store_fit(s)')])
capture(near,near.analyze,[('                loc=keep[groups[name][keep]]','                record_neighbor(spec,name,s,loc)'),
                           ('    output=[]','    neighbor_draws(values)')])
def decoded(file):
    return gzip.open(file,'rb').read() if file.suffix=='.gz' else file.read_bytes()
def check_text(name):
    if phase!='first_six':
        measured=decoded(dest/name)
        retained=decoded(source/'results'/phase/name)
        if measured!=retained:
            # Keep all rows if the historical CPU reduction path differed.
            a=comp.read(dest/name)
            b=comp.read(source/'results'/phase/name)
            assert list(a.columns)==list(b.columns) and a.shape==b.shape
            for field in a.columns:
                if a[field].dtype.kind=='f':
                    print(phase,name,field,'fresh vs retained max',abs(a[field]-b[field]).max(),flush=True)
                else:
                    assert a[field].equals(b[field]),field
        else:
            print(phase,name,'byte exact after decompression',flush=True)

rates=[]
for phase in ('all','first_three','first_six'):
    dest=out/phase
    dest.mkdir()
    for mode in ['main']+comp.TECH:
        choices=[]
        fits=[]
        fit_keys=[]
        y,coverage,screens=comp.analyze(phase,mode)
        for suffix,table in [('',y),('_coverage',coverage),('_screens',screens)]:
            name=mode+suffix+'.tsv.gz'
            comp.write(table,dest/name)
            check_text(name)
        comp.write(pd.DataFrame(choices),dest/f'{mode}_members.tsv.gz')
        print(phase,mode,'membership decisions',len(choices),'models',len(fits),flush=True)
    neighbor_ids=[]
    near.analyze(phase)
    comp.write(pd.DataFrame(neighbor_ids),dest/'neighbor_members.tsv.gz')
    check_text('neighbors.tsv.gz')
    check_text('neighbors_support.tsv')
comp.write(pd.DataFrame(rates),out/'measurements.tsv')
