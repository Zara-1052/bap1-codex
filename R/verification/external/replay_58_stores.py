"""Capture the old technical Zarr exercises, preserving the original test files in scratch."""
from pathlib import Path
import os,sys,tempfile,hashlib,importlib.util
import numpy as np
root=Path('..').resolve()
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
os.environ.update(WORK=str(work),RESEARCH=str(root),REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'))
study=root/'investigations/evoc_strands'
module=importlib.util.spec_from_file_location("original_test",study/'check.py')
check=importlib.util.module_from_spec(module)
module.loader.exec_module(check)
dest=Path("verification/external/iterations/58")
dest.mkdir(parents=True,exist_ok=True)
folder=Path(tempfile.mkdtemp(prefix="technical58_",dir=os.environ['TMPDIR']))
print('Fixture directory',folder)
for f,name in [(next(check.adult.glob('*.zarrz')),'plasmid'),(check.standard,'example')]:
    check.real(f,name=='plasmid')
    with check.zarr.ZipStore(str(f),mode='r') as store:
        a=check.zarr.open_group(store=store,mode='r')['arrays']
        c='pUC19' if name=='plasmid' else '1'
        loc=np.flatnonzero((a['strand'][:]=='+')&(a['contig'][:]==c))
        if name=='example':loc=loc[::29]
        pos=a['ref_position'][:][loc]
        y=check.ex.select(a,{c:np.column_stack([pos,np.arange(len(pos))])},
                np.arange(len(a['sample_id']))[::-1],check.ex.describe(a),block=997 if name=='plasmid' else 99999)
        np.savez_compressed(dest/(name+'.npz'),counts=y,pos=pos)
spec,query=check.ex.decode_panel()
for j,meta in enumerate(spec['datasets']):
    stage=meta['stage']
    f=folder/(stage+'.zarrz')
    truth=check.fixture(f,meta,query,1208+j)
    with check.zarr.ZipStore(str(f),mode='r') as store:
        a=check.zarr.open_group(store=store,mode='r')['arrays']
        header=check.ex.describe(a)
        order=[header['samples'].index(k) for k in meta['samples']]
        observed=check.ex.select(a,query,order,header)
        np.testing.assert_array_equal(observed,truth)
    with (dest/(stage+'.tsv')).open('w') as out:
        print('sample','sha256','paired',sep='\t',file=out)
        for k,id in enumerate(meta['samples']):
            x=truth[:,:,k,:]
            assert x.max()<65536
            r=hashlib.sha256(x.astype('<u2').tobytes()).hexdigest()
            print(id,r,((x[:,:,2]+x[:,:,3])>0).all(axis=1).sum(),sep='\t',file=out)
    print(stage,'all',truth.size,'cells pass')
