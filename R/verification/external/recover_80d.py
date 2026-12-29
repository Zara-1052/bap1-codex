"""Use astra Python with -B, fresh private BAP1_DISCORD_REF and 02b BAP1_BINS.
Rebuild only the source-side chromosome and band arrays needed for the
independent comparison. Read supplied positions, labels and fragments.
Run from research/R. No original program target is used for writes.
"""
from pathlib import Path
import os,sys,subprocess,csv,hashlib,shutil

original=Path('..').resolve()
src=original/'investigations/discordance'
cache=Path(os.environ['BAP1_DISCORD_REF']).resolve()
assert Path(os.environ['TMPDIR']).resolve() in cache.parents
assert shutil.disk_usage(cache.parent).free>49*1024**3
bins=Path(os.environ['BAP1_BINS']).resolve()
assert len(list(bins.glob('*.h5')))==194
dest=cache/'code'
data=cache/'results'
for d in [dest,data]:d.mkdir(exist_ok=False,parents=True)
def read(name): 
    with name.open() as f:return list(csv.DictReader(f,delimiter='\t'))

# Pin the runnable reference to the inspected release. All metadata
# writes go to cache/results. The only change in marks.py is limiting
# concurrent libraries. The definitions used by the R fit stay separate.
programs={original/'code/core/common.py':'acce928f60894d96d9657ebca2033b836560a5ed5ac7531df27de2d22f060464',
          src/'code/regions.py':'d2eab4a58ea43eda6cdb9ea85f22855f5a8e83947db10ad6b9bc1c353b781284',
          src/'code/marks.py':'df52e600ca181176e2478fd4cffbf4b9a9e03cf4d3a39c3665195e17d6167b71'}
for path,sha in programs.items():
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    text=path.read_text()
    if path.name=='common.py':
        text=text.replace('S = W / "retained/signal"', 'S = Path(os.environ["BAP1_BINS"])')
    if path.name=='regions.py':
        text=text.replace("BIG=W/'retained/discordance'","BIG=HERE")
    if path.name=='marks.py':
        text=text.replace('ThreadPoolExecutor(5)','ThreadPoolExecutor(3)')
    assert text!=path.read_text()
    (dest/path.name).write_text(text)
shutil.copyfile(src/'results/regions.parquet',data/'regions.parquet')
env=dict(os.environ,RESEARCH=str(original),WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
         REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'),BAP1_BINS=str(bins),
         PYTHONPATH=str(dest),PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',
         OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
subprocess.run([sys.executable,'-B','-u','marks.py'],cwd=dest,env=env,check=True)
a=read(src/'results/marks_qc.tsv')
b=read(data/'marks_qc.tsv')
assert len(a)==len(b)==126
columns=['name','sha256','readable','unique','n']
for x,y in zip(a,b):
    assert all(x[k]==y[k] for k in columns),x['name']
print('All 126 source reconstructions match their original array digests')
