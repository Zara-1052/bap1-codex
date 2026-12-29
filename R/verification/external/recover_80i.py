"""Recover independent tree comparisons in private BAP1_DISCORD_REF.
Run with the astra interpreter, -B and one BLAS thread per process.
Use the release regional table referenced by the Git LFS pointer.
No download, controller or fit from an earlier recovery directory.
"""
import os,csv,sys,hashlib,subprocess,shutil
from pathlib import Path
from itertools import product
from concurrent.futures import ThreadPoolExecutor
root=Path('..').resolve()
src=root/'investigations/discordance'
store=Path(os.environ['BAP1_DISCORD_REF']).resolve()
assert Path(os.environ['TMPDIR']).resolve() in store.parents
assert shutil.disk_usage(store).free>48*1024**3
build=store/'tree_recovery'
code=build/'code'
code.mkdir(parents=True,exist_ok=False)
(build/'models').mkdir()
results=src/'results'
data=results/'regional.parquet'
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
if data.stat().st_size<512:
    version,key,size=data.read_text().splitlines()
    digest=key.split(':')[1]
    data=root/'.git/lfs/objects'/digest[:2]/digest[2:4]/digest
    assert sha(data)==digest and data.stat().st_size==int(size.split()[1])
print('Regional input',sha(data),data.stat().st_size)
with Path('verification/source_inventory.tsv').open() as f:
    manifest={r['source']:r['sha256'] for r in csv.DictReader(f,delimiter='\t')}
for name in ['common','regions','panels','profiles','describe','regional_data','regional_model','tree_recovery']:
    p=(root/'code/core' if name=='common' else src/'code')/(name+'.py')
    assert manifest[p.relative_to(root).as_posix()]==sha(p)
    text=p.read_text()
    if name=='regions':
        text=text.replace("BIG=W/'retained/discordance'","BIG=HERE")
        assert 'BIG=HERE' in text
    if name=='regional_model':
        assert text.count("TAB/'regional.parquet'")==1
        text=text.replace("TAB/'regional.parquet'",'Path('+repr(str(data))+')')
    (code/p.name).write_text(text)
env=dict(os.environ,RESEARCH=str(root),WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
         REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'),PYTHONPATH=str(code),
         PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',JOBLIB_MULTIPROCESSING='0',
         OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
def fit(args):
    cohort,target,part=args
    subprocess.run([sys.executable,'-B','-u','tree_recovery.py',cohort,target,str(part)],
                   cwd=code,env=env,check=True)
    name=f'{cohort}_{target}_{part}.pq'
    file=build/'models/folds'/name
    return [name,file.stat().st_size,sha(file)]
tasks=list(product(['all','local'],['adult_T','adult_share','all_CAC_diff'],range(5)))
with ThreadPoolExecutor(max_workers=3) as pool:
    records=list(pool.map(fit,tasks))
with Path('verification/external/80i_recovered.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['file','bytes','sha256']);w.writerows(records)
print('Completed',len(records),'independent fold fits')
