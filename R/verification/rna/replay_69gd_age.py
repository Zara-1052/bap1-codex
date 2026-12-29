# verification/rna/replay_69gd_age.py
# From research/R in astra. Redirect both versions before execution.
# Only verification reads the instrumented membership and deletion arrays.
import hashlib
import inspect
import os
from pathlib import Path
import shutil
import sys
import numpy as np
import pandas as pd

research=Path.cwd().parent
work=Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(research),WORK=str(work),REPOS=str(work.parent/'repos'))
original=research/'investigations/granule_dna'
audit=research/'reviews/age_transfer'
sys.path[:0]=[str(original),str(research/'code/core'),str(audit)]
import overlap_age as main
import recount as independent
import orientation as orient

out=Path(os.environ.get("GRANULE_SHARED_REPLAY","verification/rna/iterations/granule/shared"))
out.mkdir(parents=True,exist_ok=False)
main.TAB=out
independent.OUT=out
orient.OUT=out
shutil.copyfile(original/'results/counts_all.tsv',out/'counts_all.tsv')

def capture(module,func,markers):
    text=inspect.getsource(func)
    for match,addition in markers:
        assert text.count(match)==1
        text=text.replace(match,match+'\n'+addition)
    exec(compile(text,'<'+module.__name__+' with saved fit inputs>','exec'),vars(module))

def record_selection(method,details,loc):
    index=len(records)
    sha=hashlib.sha256(loc.astype('<i4').tobytes()).hexdigest()
    records.append(dict(model=index,n=len(loc),ordered_sha=sha,**details))
    np.savez_compressed(out/(method+str(index)+'_ids.npz'),ids=loc.astype('<i4'))
def record_model(method,y,values):
    np.savez_compressed(out/(method+str(len(records)-1)+'_fit.npz'),responses=y,omissions=values)
def write_design(name,x):
    np.savez_compressed(out/(name+'_design.npz'),x=x)
def write_models(name):
    pd.DataFrame(records).to_csv(out/(name+'_keys.tsv'),sep='\t',index=False)
def write_summary(name,table):
    table.to_csv(out/(name+'_full.tsv'),sep='\t',index=False)
for module in [main,independent]:
    module.record_selection=record_selection
    module.record_model=record_model
    module.write_design=write_design
    module.write_summary=write_summary

records=[]
capture(main,main.main,[
  ("    X=em.matrix(frame)","    write_design('shared',X)"),
  ("                    key=(group,count,rule)",
   "                    record_selection('shared',dict(group=group,minimum=count,rule=rule,screen=s),loc)"),
  ("                    results[key][s]=a","                    record_model('shared',obs,a)"),
  ("    summary=pd.DataFrame(values)","    write_summary('shared',summary)")])
main.main()
write_models('shared')
for name in ['shared_ages.tsv','shared_ages_coverage.tsv']:
    assert (out/name).read_bytes()==(original/'results'/name).read_bytes(),name

records=[]
capture(independent,independent.run,[
  ("    X=design(panel)","    write_design('audit',X)"),
  ("            loc=np.flatnonzero(screen & complete)",
   "            record_selection('audit',dict(**details,screen=s),loc)"),
  ("            by_screen.append(b)",
   "            record_model('audit',y,np.stack([b[k] for k in "+repr(main.EFFECTS)+"],axis=1))"),
  ("    summary=pd.DataFrame(all_rows)","    write_summary('audit',summary)")])
independent.run()
write_models('audit')
for name in ['recount.tsv','coverage.tsv']:
    assert (out/name).read_bytes()==(audit/name).read_bytes(),name

selections=[]
def record_probe(run,keep):
    rows=keep.copy()
    rows['run']=run
    rows['source_row']=rows.index
    selections.append(rows)
orient.record_probe=record_probe
capture(orient,orient.probe,[("        keep=rows.iloc[np.linspace(0,len(rows)-1,min(16,len(rows)),dtype=int)]",
                           "        record_probe(run,keep)")])
orient.recount()
pd.concat(selections,ignore_index=True).to_csv(out/'chosen_probes.tsv',sep='\t',index=False)
assert (out/'probes.tsv').read_bytes()==(audit/'probes.tsv').read_bytes()
print('Both sets of estimates and all coverage and orientation tables are byte exact')
