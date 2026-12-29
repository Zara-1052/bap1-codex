"""Independent review of actual positions and measurements with a local LFS decoder."""
from pathlib import Path
import sys,os,hashlib,inspect
import numpy as np
import pandas as pd
root=Path('..').resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
                   JOBLIB_MULTIPROCESSING="0")
study=root/'investigations/discordance'
code=study/'code'
tab=study/'results'
sys.path[:0]=[str(code),str(root/'code/core')]

study_review=root/'reviews/synthesis_region_check'
scripts=study_review/'code'
sys.path.insert(0,str(scripts))
pointer=tab/'regional.parquet'
key=pointer.read_text().splitlines()[1].split(':')[-1]
archive=root/'.git/lfs/objects'/key[:2]/key[2:4]/key
assert archive.stat().st_size==184678272
with archive.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==key
original_read=pd.read_parquet
def read(file,*args,**opts):
    return original_read(archive if Path(file)==pointer else file,*args,**opts)
pd.read_parquet=read
proof=Path("verification/external/iterations/85/components")
proof.mkdir(parents=True,exist_ok=True)
sys.argv=[sys.argv[0],str(proof)]
import shared as src
def save(t,n):
    p=proof/Path(n).with_suffix('.parquet')
    print(n,t.shape)
    assert not p.exists(),p
    t.to_parquet(p,index=False,compression='zstd')
src.emit=save
def file_sha(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def module_text(name):
    f=scripts/(name+'.py')
    assert file_sha(f)+'  code/'+f.name in (study_review/'logs'/('sources_first.log' if name=='sources' else name+'_checked.log')).read_text()
    return f.read_text()

import sources,estimates,rank,signs,plot
for name in ('sources','estimates','rank','signs','plot'):module_text(name)
# Each captured array comes from the verification-stage calculation,
# before the archived TSV export or the final absolute-difference check.
counts=[]
def keep(a,b,label,tol=1e-9):
    source_compare(a,b,label,tol)
    if label.endswith('library M,H,T'):
        counts.append(np.asarray(a))
sites=[]
def trace(chrom,start,fa):
    positions=contexts(chrom,start,fa)
    sites.append(dict(chrom=chrom,start=start,n=len(positions),
        digest=hashlib.sha256(np.asarray(start+positions,dtype='<i4').tobytes()).hexdigest()))
    return positions
source_compare=sources.compare
sources.compare=keep
contexts=sources.contexts
sources.contexts=trace
sources.main()
np.save(proof/'direct_cg.npy',np.vstack(counts))
pd.DataFrame(sites).to_csv(proof/'cac_positions.tsv',sep='\t',index=False)
x=src.calculate(src.panel())
y=estimates.check_measures(x)
r=estimates.check_map(y)
estimates.check_hubs(y)
estimates.check_blocks()
save(r,'correlations')
save(pd.DataFrame(estimates.CHECK,columns=['quantity','values','missing','max_abs_error','tolerance']),'portable_checks')
p=src.pilot_panel(y)
pops=[]
for label,sex,z in rank.populations(p):
    pops.append(pd.DataFrame(dict(population=label,sex=sex,index=z.index)))
save(pd.concat(pops,ignore_index=True),'populations')
y,w=rank.check(p)
save(y,'response_rank')
save(w,'response_rank_chrom')
save(signs.compare(p),'signs')
save(plot.make_data(),'figure')
for label,log in [('design','design'),('pre_units','final')]:
    old=study_review/f'logs/plot_{label}.py.source'
    assert file_sha(old)+'  code/plot.py' in (study_review/f'logs/plot_{log}.log').read_text()
    assert old.read_text().split('def render')[0]==module_text('plot').split('def render')[0]
print('Both earlier data computations identical')
