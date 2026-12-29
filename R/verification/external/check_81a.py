"""Run with astra -B after recover_81.py. Match the actual ordered
vectors from the rebuilt chromosome streams to both the new R
extraction and original vectors archived at the first comparison.
"""
from pathlib import Path
import pandas as pd,numpy as np,hashlib,h5py
root=Path("verification/external")
def tab(path):
    return pd.read_csv(path,sep='\t')
tables=Path('81_joint_sites/tables')
base=Path('81_joint_sites/noncg')
inputs=tab(tables/'CH_inputs.tsv')
original=tab('../investigations/contacts/results/deep_files.tsv')
for row in inputs.itertuples():
    target=original[original.path.map(lambda p:Path(p).name)==row.file]
    assert len(target)==1 and row.bytes==target.bytes.item() and row.sha256==target.sha256.item()
def digest(a):
    h=hashlib.sha256()
    for start in range(0,len(a),1_000_000):h.update(a[start:start+1_000_000].tobytes())
    return h.hexdigest()
keys=['chrom','context','field','n']
r=tab(tables/'CH_files.tsv')
v=tab(root/'81_restored_vectors.tsv')
a=tab(root/'81a.tsv')
x=v.merge(r,on=keys,validate='one_to_one').merge(a[keys+['expected']],on=keys,validate='one_to_one')
assert len(x)==len(v)==len(a)==len(r)==228
x['all_equal']=(x.recovered==x.expected)&(x.sha256==x.expected)&(x.R_digest==x.expected)
assert x.all_equal.all()
for chrom,group in x.groupby('chrom'):
    with h5py.File(base/(chrom+'.h5'),'r') as f:
        for row in group.itertuples():
            if row.context in ['CAC','CC']:
                assert digest(f[row.context][row.field])==row.expected
print(x.groupby('field').n.sum())
x.to_csv(root/'81a_rebuilt.tsv',sep='\t',index=False)
f=tab(root/'81_restored_files.tsv')
for field in ['em','profile','pilot']:
    print(field,'matching whole files',sum(f[field+'_sha']==f[field+'_logged']),'of',len(f))
# HDF5 creation timestamps, padding or storage differ by write. Report
# that difference separately. Require exact ordered vectors throughout.
assert (f.profile_sha==f.profile_logged).all() and (f.pilot_sha==f.pilot_logged).all()
