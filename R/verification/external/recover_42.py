"""Run from research/R with astra Python -B and the full 02b BAP1_BINS.
BAP1_LINEAGE_REF must be a new location inside private TMPDIR. Use
replay_41_history.py outputs for Frank exclusion. The four assay tables
are compared chromosome by chromosome in check_42d.R without saving
another broad matrix to disk. Original launchers are never called.
"""
from pathlib import Path
import os,sys,csv,hashlib
repo=Path('..').resolve()
base=Path(os.environ['BAP1_LINEAGE_REF']).resolve()
assert Path(os.environ['TMPDIR']).resolve() in base.parents
base.mkdir(parents=True,exist_ok=False)
code=base/'core'
code.mkdir()
bins=Path(os.environ['BAP1_BINS']).resolve()
assert len(list(bins.glob('*.h5')))==194
frank=Path('verification/external/iterations/41')/os.getenv('BAP1_REPLAY_41','history1')
frank=(frank/'retained/development/frank/anchors.parquet').resolve()
assert frank.is_file()
with Path('verification/source_inventory.tsv').open() as f:
    manifest={r['source']:r['sha256'] for r in csv.DictReader(f,delimiter='\t')}
def inspect(p):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==manifest[p.relative_to(repo).as_posix()]
    return p.read_text()
os.environ.update(RESEARCH=str(repo),WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
    REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'),BAP1_BINS=str(bins))
for name in ['common','measure','regions','external','track_catalog']:
    path=repo/'code/core'/(name+'.py')
    text=inspect(path)
    if name=='common':
        text=text.replace('S = W / "retained/signal"', 'S = Path(os.environ["BAP1_BINS"])')
    if name=='external':
        # Return the calculated DataFrame before serialization. Stop
        # the parent writer after preparing the complete request list.
        text=text.split('    with ThreadPoolExecutor(workers)')[0]
        old='x.to_parquet(folder/f"{chrom}.parquet",index=True,compression="zstd")'
        assert text.count(old)==1
        text=text.replace(old,'return x.reset_index(drop=True)')
    (code/path.name).write_text(text)
initial=inspect(repo/'investigations/lineage/anchors.py')
text=initial[:initial.index('def ref_libs():')]
text=text.replace('from reference import *','from common import *\nLV=Path(os.environ["BAP1_LINEAGE_REF"])\nWD=W/"downloads/lineage"\nOUTL=LV')
text=text.replace("W/'retained/development/frank/anchors.parquet'",'Path('+repr(str(frank))+')')
assert 'from reference' not in text and 'W/\'retained/development' not in text
(code/'anchors.py').write_text(text)
sys.path.insert(0,str(code))
import anchors,external
anchors.metadata()
# Both the old and new executions read the published nine-digit TSV
# before measuring. The labeled positions are independently re-derived.
x=anchors.read(base/'cre_coordinates.tsv.gz',low_memory=False)
external.quantify(x,base,dict(core=200,near=500,local=2000,regional=10000))
print('Rebuilt anchors and requests',len(x))
