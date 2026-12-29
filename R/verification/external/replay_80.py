"""Check the early, failed operations with the source identities in
the original logs. Run from research/R with the astra interpreter.
The original results are read-only. No controller is executed.
"""
from pathlib import Path
import os,sys,traceback,hashlib,ast
import numpy as np
import pandas as pd

root=Path('..').resolve()
work=Path(os.getenv('BAP1_WORK','/data2/codex/work'))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"))
study=root/'investigations/discordance'
code=study/'code'
tab=study/'results'
sys.path[:0]=[str(code),str(root/'code/core')]
dst=Path('verification/external/iterations')/os.getenv('BAP1_REGIONAL_AUDIT','80_source_rebuilt')
dst.mkdir(exist_ok=True,parents=True)
records=[]

def release(name,text,log):
    earlier=(study/'logs'/(log+'.log')).read_text().splitlines()
    digest=next(row.split()[0] for row in earlier if row.endswith('  code/'+name+'.py'))
    assert hashlib.sha256(text.encode()).hexdigest()==digest
    print(log,digest,flush=True)
    (dst/(log+'.source.txt')).write_text(text)
    return digest

def isolate(text,filename):
    scope={'__file__':str(code/filename),'__name__':'original_scope'}
    tree=ast.parse(text)
    tree.body=[s for s in tree.body if not isinstance(s,ast.If)]
    exec(compile(tree,filename,'exec'),scope)
    return scope

def expect(label,fn,kind,needle):
    try:fn()
    except kind as error:
        message=traceback.format_exc()
        assert needle in message
        (dst/(label+'.txt')).write_text(message)
        print(label,type(error).__name__,str(error),flush=True)
        records.append(dict(label=label,error=type(error).__name__,first_message=str(error)))
    else:raise AssertionError("Unexpected success "+label)

# The original early call wrote the region rows before the date
# selection failed. Read those frozen inputs and direct new writes here.
s=(code/'regions.py').read_text()
s=''.join(line for line in s.splitlines(True) if 'assert mat.shape' not in line)
s=s.replace('.transpose(1,0,2)','')
release('regions',s,'regions')
region=isolate(s,'regions.py')
region['TAB']=dst
peaks=pd.read_parquet(tab/'regions.parquet').query("panel=='element'")
expect('selection_axis',lambda:region['select_elements'](peaks),IndexError,
        'boolean index did not match indexed array')

# Metadata initially accessed the DataFrame comparison method gt,
# not the column with the same name.
s=(code/'marks.py').read_text().replace('meta["gt"].isin','meta.gt.isin')
release('marks',s,'marks_pilot')
mark=isolate(s,'marks.py')
mark['TAB']=dst
expect('metadata_attribute',mark['metadata'],AttributeError,'has no attribute')

# The first regional frame was missing one column. Build it from
# the original 34 context, count grid and chromosome summaries.
# Retain the field check instead of a second large Parquet copy.
source=(study/'logs/region_data_initial.py.source').read_text()
release('regional_data',source,'region_data')
old="x.to_parquet(TAB/'regional.parquet',index=False,compression='zstd')"
assert source.count(old)==1 and source.count("write(")==2
scope=isolate(source.replace(old,"capture_frame(x)"),'regional_data.py')
def save(d,path):d.to_csv(dst/path.name,sep='\t',index=False)
scope['write']=save
scope['CACHE']=Path(os.environ['BAP1_DISCORD_REF'])/'regional'
def capture(d):
    global initial
    initial=d
scope['capture_frame']=capture
scope['combine']()
assert 'kept_bp' not in initial
# Rebuild the last staged calculation in memory on the same independent
# source inputs. The temporary file is gone. Compare against the
# authenticated release or its verified local large-file object.
target=tab/'regional.parquet'
staging=target
if target.stat().st_size<512:
    version,key,size=target.read_text().splitlines()
    oid=key.split(':')[1]
    staging=root/'.git/lfs/objects'/oid[:2]/oid[2:4]/oid
    assert staging.stat().st_size==int(size.split()[1])
    with staging.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==oid
complete=pd.read_parquet(staging)
assert complete[initial.columns].equals(initial)
pd.DataFrame({'field':initial.columns,'changed':0}).to_csv(dst/'preserved_fields.tsv',sep='\t',index=False)
model=isolate((code/'regional_model.py').read_text(),'regional_model.py')
expect('missing_kept_bp',lambda:model['prepare'](initial.loc[initial.valid],'outside',[],[]),
        AttributeError,'kept_bp')
new=(code/'regional_data.py').read_text().replace("TAB/'regional_new.pq'","BIG/'regional_new.pq'")
release('regional_data',new,'region_columns')
# The original rename failed across devices. Rebuild the complete
# release values immediately before the serialization and rename.
before=new[:new.index("    x.to_parquet(tmp,")]+"    return x\n"
again=isolate(before,'regional_data_complete.py')
again['write']=save
again['CACHE']=scope['CACHE']
rebuilt=again['combine']()
pd.testing.assert_frame_equal(rebuilt,complete,check_exact=True)
print('All revised regional fields agree',rebuilt.shape)
digest=hashlib.sha256(staging.read_bytes()).hexdigest()
target=tab/'regional.parquet'
if target.stat().st_size<200:
    expected=target.read_text().splitlines()[1].split(':')[1]
else:expected=hashlib.sha256(target.read_bytes()).hexdigest()
assert digest==expected
print('release digest',digest,'rows',len(complete),'previous columns',len(initial.columns))
pd.DataFrame(records).to_csv(dst/'failed_operations.tsv',sep='\t',index=False)
