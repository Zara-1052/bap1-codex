# verification/rna/replay_69gd_counts.py
# From research/R use astra Python. Record chosen event IDs from the
# historical program, and run its additional six-block option on real data.
# The transformed source only appends fingerprints and redirects outputs.
import hashlib
import inspect
import os
from pathlib import Path
import shutil
import sys

research = Path.cwd().parent
work = Path(os.getenv('BAP1_WORK','/data2/codex/work'))
os.environ.update(RESEARCH=str(research),WORK=str(work),REPOS=str(work.parent/'repos'))
folder=research/'investigations/granule_dna'
sys.path[:0]=[str(folder),str(research/'code/core')]
import aggregate as original

out=Path(os.getenv("GRANULE_COUNTS_REPLAY","verification/rna/iterations/granule/aggregation"))
out.mkdir(exist_ok=False,parents=True)
original.KEEP=out
original.TAB=out/'results'
original.TAB.mkdir()
shutil.copyfile(folder/'results/runs.tsv',original.TAB/'runs.tsv')
# The raw.jobs function reads the original, immutable run catalogue.
# aggregate.run writes only into the fresh results and panels trees.
assert original.hash_file(folder/'aggregate.py')=='4ce928a0ed593cf625baefdc7e489e63130e3439a1814a95a099ae738947038e'
def digest(array):
    return hashlib.sha256(array.tobytes()).hexdigest()
def record(chrom,what,method,data,indices,selected):
    rows.append(dict(chrom=chrom,stage=what[0],chem=what[1],rule=method,
                     events_sha=digest(data.astype('<u8',copy=False)),
                     candidate_sha=digest(indices.astype('<i4')),
                     selected_sha=digest(selected.astype('<i4'))))
source=inspect.getsource(original.count)
line='        ids=i[selected]'
assert source.count(line)==1
source=source.replace(line,line+'\n        record(chrom,what,method,z,i,ids)')
original.record=record
exec(compile(source,'<aggregate.count with selected rows>','exec'),vars(original))
for phase in ('first_three','first_six','all'):
    rows=[]
    original.run(phase)
    original.write(original.pd.DataFrame(rows),original.TAB/f'choices_{phase}.tsv')
    if phase!='first_six':
        for target in ['raw_inputs','counts','support']:
            name=f'{target}_{phase}.tsv'
            assert (folder/'results'/name).read_bytes()==(original.TAB/name).read_bytes(),name
        print('Raw manifest, compressed NPZ hashes, summary cells reproduced',phase,flush=True)
