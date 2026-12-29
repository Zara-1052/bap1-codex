"""Astra python -B verification/rna/replay_65ge_members.py from research/R.
Isolate both legacy eligibility versions, plus the restored endpoint
and report checks. Set GST_ELIGIBILITY=initial or updated before running.
"""
from pathlib import Path
import os,sys,hashlib,types
import numpy as np
import pandas as pd
root=Path.cwd()
research=root.parent
study=research/"reviews/final"
label=os.environ.get("GST_ELIGIBILITY","updated")
assert label in ["initial","updated"]
os.environ.update(RESEARCH=str(research),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path[:0]=[str(research/"code/core"),str(study)]
out=root/"verification/rna/iterations/gst"/os.environ.get("GST_ELIGIBILITY_OUT","eligibility")/label
out.mkdir(parents=True,exist_ok=False)
def write(data,name):
    data.to_csv(out/name,sep="\t",index=False,na_rep="NA")
source=study/"legacy_gene_eligibility.py"
f=source if label=="updated" else study/"initial/legacy_gene_eligibility.py.txt"
print(label,f,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
text=f.read_text()
def membership(z,peaks,local,keep):
    write(z.reset_index(),"all_symbols.tsv.gz")
    w=peaks[["SYMBOL","seqnames","start","end","gain"]].copy()
    w["local"]=local
    if keep is not None:w["clean"]=keep
    write(w,"peak_members.tsv.gz")
# The initial script uses the old path location, including its input folders.
# Redirect HERE *after* initializing its read-only source paths.
marker="    bad=(~z.aligned)|z.gain_ambiguous"
assert text.count(marker)==1
text=text.replace(marker,"    membership(z,peaks,local,"+("keep" if label=="updated" else "None")+")\n"+marker)
ns=types.ModuleType("legacy_gene_eligibility")
ns.__file__=str(source)
ns.membership=membership
exec(compile(text,str(f),"exec"),ns.__dict__)
ns.HERE=out
assert ns.RESEARCH==research
raw=ns.estimands
old_save=ns.save
def save(frame,name):
    old_save(frame,name)
    write(frame,name+"_unrounded.tsv")
ns.save=save
def strata(table,n1,n0,w):
    data=table.copy()
    data["mass"]=w
    data["measurement"]=len(records)+1
    full.append(data.reset_index(drop=True))
ns.strata_trace=strata
text=text.replace("    p1=w@(table.a/n1)","    strata_trace(table,n1,n0,w)\n    p1=w@(table.a/n1)")
start=text.index("def estimands(")
end=text.index("def sensitivity(")
exec(compile(text[start:end],str(f),"exec"),ns.__dict__)
raw=ns.estimands
records=[]
full=[]
branch="release"
def trace(data,flag,call,fields):
    ans=raw(data,flag,call,fields)
    omitted=set(ns.AUTO)-set(data.chrom)
    assert len(omitted)<2
    names=["gain_coord","n_gain","rest_coord","n_rest","pct_gain","pct_rest",
        "gap_pp","log_odd","n_strata","ess_gain","ess_rest"]
    records.append(dict(branch=branch,flag=flag,outcome=call,strata="+".join(fields) or "none",
          omitted=next(iter(omitted),"none"),eligible=len(data),**dict(zip(names,ans))))
    return ans
ns.estimands=trace
ns.main()
if label=="initial":
    manifest=study/"initial/eligibility.sha256"
    for line in manifest.read_text().splitlines():
        digest,path=line.split()
        target=out/Path(path).name
        actual=hashlib.sha256(target.read_bytes()).hexdigest()
        print("INITIAL DIGEST",target.name,actual,actual==digest)
        assert actual==digest
else:
    sys.modules["legacy_gene_eligibility"]=ns
    f=study/"coordinates/finalize.py"
    ref=dict(__name__="finalize_eligibility",__file__=str(f))
    exec(compile(f.read_text(),str(f),"exec"),ref)
    # Only gst() is invoked. All writes use the private folder,
    # including the two compressed exports.
    def private_write(data,path,**kwargs):
        write(data,path.name)
    ref["write"]=private_write
    branch="restored"
    ref["gst"]()
    f=research/"verification/report_tables.py"
    report=dict(__name__="report_check",__file__=str(f))
    exec(compile(f.read_text(),str(f),"exec"),report)
    report["corrected_dna"]()
    report["raw_exposure"]()
write(pd.DataFrame(records),"deletions.tsv")
write(pd.concat(full,ignore_index=True),"strata.tsv.gz")
print(label,"full estimates and omissions",len(records),"stratum observations",sum(map(len,full)),flush=True)
