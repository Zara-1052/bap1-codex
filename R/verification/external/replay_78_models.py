"""Recover both original transfer revisions and retain the site indices,
strata, ordering and historical assay statistics for independent checks.
All writes of the imported programs are replaced before function calls.
"""
from pathlib import Path
import hashlib, os, sys
import numpy as np
import pandas as pd
root=Path('..').resolve()
os.environ.update(RESEARCH=str(root), WORK=os.getenv('BAP1_WORK','/data2/codex/work'),
                  REPOS=os.getenv('BAP1_REPOS','/data2/codex/repos'))
study=root/'investigations/tet_reference'
code=study/'code'
sys.path[:0]=[str(code),str(root/'code/core')]

import transfer, array_heldout, inspect
dest=Path("verification/external/iterations/78")
source=(code/'transfer.py').read_text()
second=source[:source.index("            if lab=='EK' and fold is None:")]+source[source.index("            out.append(dict(**metadata"):]
first=second.replace("'all_sites'","'all'")
historic=pd.read_parquet(transfer.K/'mm285.parquet')
def save(x,path):
    name=path.name.split('.')[0]
    x.to_parquet(output/f'{name}.parquet',index=False)
def run(text,origin):
    f=dict(__name__='isolated_source')
    exec(compile(text,origin+'.py','exec'),f)
    f['write']=save
    return f
for revision,stamp,log in [('initial',first,'transfer'),('labels',second,'transfer_labels'),('final',source,'cortex_se')]:
    digest=hashlib.sha256(stamp.encode()).hexdigest()
    assert digest==(study/'logs'/f'{log}.log').read_text().splitlines()[3].split()[0]
    print(revision,digest,flush=True)
    if revision!='final':
        output=dest/revision
        output.mkdir(exist_ok=True)
        (output/'transfer.txt').write_text(stamp)
        f=run(stamp,revision)
        a=f['assays'](historic)
        f['region_panel'](historic,a)
        f['transfer'](historic,a)
        del a
check=(code/'array_heldout.py').read_text()
line='    link=link[~link.processed.str.startswith("Hxd8_")].copy()\n'
assert check.count(line)==1
# Reproduce the first shared chip directly. No scores were generated
# in that attempt. The archived traceback identifies this assertion.
old=check.replace(line,'')
f=run(old,'first_chip')
try: f['comparison'](historic,transfer.assays(historic))
except AssertionError as err:
    info=err.__traceback__
    while info.tb_next:info=info.tb_next
    line=old.splitlines()[info.tb_lineno-1].strip()
    assert 'assert not set(link' in line
    chip=info.tb_frame.f_locals['link']
    overlap=set(chip[chip.half==0].chip)&set(chip[chip.half==1].chip)
    assert len(overlap)==1
    print('First split stopped',line,overlap,flush=True)
    chip[chip.chip.isin(overlap)].to_parquet(dest/'bridge.parquet',index=False)
else: raise AssertionError('First split unexpectedly passed')
for stamp,d in [('historical',historic),('documented',pd.read_parquet(dest/'documented.parquet'))]:
    output=dest/stamp
    output.mkdir(exist_ok=True)
    regions={};masks={};assignments={};signals={}
    def selection(route,fold,score,subset,matching,levels,signal,low,high):
        sel=f'{route}.{fold}.{score}.{subset}.{matching}'
        masks[f'{route}.{fold}.{matching}']=np.asarray(levels,dtype='i4')
        signals[f'{route}.{fold}.{score}']=signal
        col=np.zeros(len(d),dtype='i4')
        col[low]=-(np.arange(len(low))+1)
        col[high]=np.arange(len(high))+1
        assignments[sel]=col
    patched=source.replace('        n=mask.sum()','        regions[label]=np.asarray(mask,dtype=bool)\n        n=mask.sum()')
    location='                    metadata=dict(test_fold='
    assert patched.count(location)==1
    patched=patched.replace(location,"                    selection('original',fold,score,subset,adj,factor,signal,low,high)\n"+location)
    f=run(patched,'transfer')
    f.update(selection=selection,regions=regions)
    a=f['assays'](d)
    f['region_panel'](d,a)
    f['transfer'](d,a)
    # The corrected selection alters the type II probe population.
    # Use the separately decoded dye correlations for the chip check.
    def read(file,**kwargs):
        if file.name!='array_label_check.tsv.gz':return pd.read_csv(file,sep='\t',**kwargs)
        blocks=[]
        for assay in ['BS','bACE']:
            table=pd.read_parquet(dest/f'{stamp}_{assay}_r.parquet')
            blocks.append(table.melt('raw',var_name='processed',value_name='centered_r'))
        return pd.concat(blocks,ignore_index=True)
    location="                for y,x in [('KO','WT'),('Hxd','WT'),('AK','AC')]:"
    assert check.count(location)==1
    patched=check.replace(location,"                selection('chip',fold,group,'all',match,levels,signal,lo,hi)\n"+location)
    held=run(patched,'heldout')
    held.update(read=read,selection=selection)
    held['comparison'](d,a)
    for label,columns in [('regions',regions),('masks',masks),('assignments',assignments),('signals',signals)]:
        print(stamp,label,len(columns),flush=True)
        pd.DataFrame(columns).to_parquet(output/f'{label}.parquet',index=False,compression='zstd')
    del a
