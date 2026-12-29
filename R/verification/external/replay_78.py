"""Independent probe, control and IDAT checks in the archived astra environment.
Read original code and inputs, capture outputs only underneath iterations/78.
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

import cortex, array_qc as qc, gzip, tarfile, re
dest=Path("verification/external/iterations/78")
dest.mkdir(parents=True,exist_ok=True)
for file in ['cortex','array_qc','transfer','array_heldout','plots']:
    print(file,hashlib.sha256((code/f'{file}.py').read_bytes()).hexdigest(),flush=True)
m=cortex.read(cortex.U/'manifest.tsv.gz',usecols=['CpG_chrm','CpG_beg','CpG_end','Probe_ID',
                   'address_A','target','mapQ_A','mapQ_B','type']).rename(columns={
                       'CpG_chrm':'chrom','CpG_beg':'start','CpG_end':'end'})
# Match the scope of the historical categorical index failure. The
# reader's exact initial source is absent. Its traceback records
# a categorical column index slicing failure on this merge.
source=pd.read_csv(cortex.U/'tet1.csv.gz',dtype={'Betas':'f4','ProbeID':'category','Sample':'category'})
print('Long observations',source.shape,flush=True)
a=source.pivot(index='ProbeID',columns='Sample',values='Betas')
try:
    m.merge(a,left_on='Probe_ID',right_index=True,validate='one_to_one')
except pd.errors.InvalidIndexError as err:
    print('Initial categorical merge reproduced:',err,flush=True)
    (dest/'initial_merge.txt').write_text(type(err).__name__+' '+str(err)+'\n')
else: raise AssertionError("Original failure did not recur")
del a,source
cols={}
for frame in pd.read_csv(cortex.U/'tet1.csv.gz',dtype={'Betas':'f4'},chunksize=296070):
    assert len(frame)==296070 and frame.Sample.nunique()==1
    name=frame.Sample.iat[0]
    assert name not in cols and frame.ProbeID.is_unique
    cols[name]=frame.set_index('ProbeID').Betas
d=pd.DataFrame(cols)
d.rename_axis('Probe_ID').reset_index().to_parquet(dest/'betas.parquet',index=False)
x=m.merge(d,left_on='Probe_ID',right_index=True,validate='one_to_one')
x['autosomal']=x.target.eq('CG')&x.chrom.isin(cortex.AUTO)
x['quality']=x.mapQ_A.ge(30)&(x.type.eq('II')|x.mapQ_B.ge(30))
x['unique_before']=~x.duplicated(['chrom','start'],keep=False)
high=x.autosomal&x.quality
x['unique_after']=False
x.loc[high,'unique_after']=~x.loc[high].duplicated(['chrom','start'],keep=False)
x['complete']=x[list(cols)].notna().all(axis=1)
both=high&x.complete&(x.unique_before|x.unique_after)
for name,mask in cortex.blacklists().items():
    x[name]=pd.Series(pd.NA,index=x.index,dtype='boolean')
    x.loc[both,name]=cortex.overlap_mask(x.loc[both],mask)
for label,key in [('historical','unique_before'),('documented','unique_after')]:
    x[label]=both&x[key]&~x.cre&~x.artifact
x['mm10']=pd.Series(pd.NA,index=x.index,dtype='boolean')
x['lab']=pd.Series(pd.NA,index=x.index,dtype='boolean')
new=[]
for chrom in cortex.AUTO:
    z=x[(x.historical|x.documented)&x.chrom.eq(chrom)].sort_values('start').copy()
    with np.load(cortex.C/f'{chrom}.npz') as f:
        p=f['pos']
        j=np.searchsorted(p,z.start)
        reached=(j<len(p))&(p[np.minimum(len(p)-1,j)]==z.start.values)
        assert reached.all()
        rates=f['rates'][j]
    x.loc[z.index,'mm10']=reached
    present=(rates[:,:,0]>=0).all(1)
    x.loc[z.index,'lab']=present
    z=z.drop(columns=[c for c in z if c not in d.columns and c not in ['chrom','start','end','target','Probe_ID','mapQ_A','mapQ_B','type']])
    for k in range(16):
        for j,mark in enumerate(['m','h']):
            z[f'lib{k}_{mark}']=rates[:,k,j].astype('f4')/1000
    new.append(z[present & x.loc[z.index,'documented']])
flags=['autosomal','quality','unique_before','unique_after','complete','cre','artifact','historical','documented','mm10','lab']
tmp=x[['Probe_ID']].copy()
for field in flags: tmp[field]=x[field].astype('Int32').fillna(-1).astype('int32')
tmp.to_parquet(dest/'selection.parquet',index=False)
extra=pd.concat(new,ignore_index=True)
print('Historical versus specified',len(x[x.historical&x.lab]),len(extra),flush=True)
extra.to_parquet(dest/'documented.parquet',index=False)
for label,rows in [('historical',pd.read_parquet(cortex.K/'mm285.parquet')),('documented',extra)]:
    use=rows[rows.type=='II']
    addresses=m.set_index('Probe_ID').loc[use.Probe_ID,'address_A'].to_numpy()
    assert np.all(addresses>0) and len(np.unique(addresses))==len(addresses)
    samples=dict(re.findall(r'\^SAMPLE = (GSM\d+).*?!Sample_description = (\S+)',
                           (cortex.U/'GSE271375_samples.soft').read_text(),re.S))
    signals={}
    with tarfile.open(cortex.U/'idat.tar') as tar:
        for entry in tar:
            raw=gzip.decompress(tar.extractfile(entry).read())
            gsm=entry.name.split('_')[0]
            dye=entry.name.split('_')[-1].split('.')[0]
            tag=samples[gsm].replace('HxD','Hxd')
            (chip,position),y=qc.decode(raw,addresses)
            signals[tag+'_'+dye]=y.astype('int32')
    matrix=pd.DataFrame(signals)
    print(label,matrix.shape,flush=True)
    for col in matrix:
        assert (matrix[col]>=0).all()
    if label=='documented':matrix.to_parquet(dest/'idat.parquet',index=False)
    for assay in ("BS","bACE"):
        order=[c[:-4] for c in signals if c.endswith('_'+assay+'_Red')]
        green=np.array([signals[t+'_Grn'] for t in order],dtype='f8')
        red=np.array([signals[t+'_Red'] for t in order],dtype='f8')
        processed=use[order].to_numpy().T
        raw=green/(green+red+1)
        for mat in (processed,raw):
            mat-=mat.mean(0)
            mat-=mat.mean(1,keepdims=True)
        corr=np.corrcoef(raw,processed)[:len(order),len(order):]
        frame=pd.DataFrame(corr,index=order,columns=order)
        frame.rename_axis('raw').reset_index().to_parquet(dest/f'{label}_{assay}_r.parquet',index=False)
