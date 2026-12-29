"""After recover_81.py, verify original pilot occurrence identities.
The independent source-side recomputation now runs directly on the
fresh EM HDF5 stream. This step needs no retired intermediate.
"""
from pathlib import Path
import pandas as pd
base=Path("verification/external")
old=base/'iterations/81'
def read(p):return pd.read_csv(p,sep='\t',dtype={'pair':str})
prior=pd.concat([read(old/('chr%d.tsv'%i)) for i in range(1,20)],ignore_index=True)
new=read(base/'81_restored_positions.tsv')
pd.testing.assert_frame_equal(new,prior,check_exact=True)
print(len(new),'exactly matched position digests,',new.n.sum(),'reused pilot occurrences')
