"""Run from research/R with the original astra interpreter, bytecode disabled.
The four identified versions are reconstructed from the final source
and the corresponding earlier trace. All output calls are redirected.
"""
import os, sys, hashlib, traceback
from pathlib import Path
import pandas as pd
import numpy as np

research=Path('..').resolve()
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
repos=Path(os.getenv('BAP1_REPOS','/data2/codex/repos'))
os.environ.update(RESEARCH=str(research),WORK=str(work),REPOS=str(repos))
study=research/'investigations/tet_reference'
code=study/'code'
sys.path[:0]=[str(code),str(research/'code/core')]
dest=Path("verification/external/iterations/71")
dest.mkdir(parents=True,exist_ok=True)
records=[]

def restore(script,text,log):
    filename=dest/(log+'.source.txt')
    source_hash=hashlib.sha256(text.encode()).hexdigest()
    logged=(study/'logs'/(log+'.log')).read_text().splitlines()[3].split()[0]
    print(log,source_hash,logged,flush=True)
    assert source_hash==logged
    filename.write_text(text)
    ctx={'__name__':'checked_history'}
    exec(compile(text,str(filename),'exec'),ctx)
    def capture(df,path,**kwargs):
        name=dest/(log+'_'+Path(path).name)
        df.to_csv(name,sep='\t',index=False,na_rep='NA',**kwargs)
    ctx['write']=capture
    return ctx
def stop(stage,call,kind,reason):
    try:
        call()
    except kind as err:
        trace=traceback.format_exc()
        print(trace,flush=True)
        assert reason in trace
        (dest/(stage+'.txt')).write_text(trace)
        records.append(dict(stage=stage,type=type(err).__name__,cause=reason))
    else:
        raise ValueError('missing failure '+stage)

# 71a and 71f. Only a display name was removed. The second change
# prevents one track from adding an unmatched cytosine to a dyad.
p=(code/'panels.py').read_text().replace("'Fbxw11']","'Fbxw11','Maco1']")
pc=restore('panels',p,'panels')
stop('panels',pc['genes'],KeyError,'Maco1')
v=(code/'verify.py').read_text().replace("                b[:,~same]=np.nan\n","")
vc=restore('verify',v,'verify')
stop('verify',vc['main'],AssertionError,'33.333324640989304')

# 72a/b. The first traceback prints the exact failed subtraction,
# but the rest of that first file has not been uniquely recovered.
# Repeat this single statement on the archived core and flank tables.
s=(code/'spatial.py').read_text()
s=s[:s.index('def early_half')]+s[s.index('def library_profiles'):]
s=s.replace(' if stage=="adult" else early_half(libs)','')
sp=restore('spatial',s,'spatial_fixed')
np.save(dest/'chromosome_draws.npy',sp['BOOT'])
e,c,f=sp['paired']('libraries')
stop('spatial',lambda: c-f,TypeError,"unsupported operand type(s) for -: 'str' and 'str'")
del c,f
sp['library_profiles']()
pd.DataFrame(dict(sp['panels'](e))).to_parquet(dest/'panels.parquet',index=False)
del e

# 72d. The first version attempted chromosome resampling even
# where one of the multinomial draws had no eligible observations.
g=(code/'genes.py').read_text()
g=g.replace(" if g.loc[a.index,'chrom'].nunique()>=10 else np.full((1,len(a.columns)),np.nan)","")
g=g.replace(" and g.loc[a.index,'chrom'].nunique()>=10","")
gs=restore('genes',g,'genes')
gene,dna=gs['primary']()
state=gs['assess'](dna)
stop('genes',lambda: gs['summarize'](gene,state,gs['gene_groups'](gene),'primary'),
     AssertionError,'assert (den>0).all()')
pd.DataFrame(records).to_csv(dest/'failures.tsv',sep='\t',index=False)
print('Logged stops and initial P12 pairing replayed',flush=True)
