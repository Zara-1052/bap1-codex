# Preserve the failed overlap release by its exact logged hash.
# All phenotype inputs are read only. Save memberships before fitting.
from pathlib import Path
import numpy as np,pandas as pd,sys,os,hashlib,traceback
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
root=Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable,JOBLIB_MULTIPROCESSING="0")
study=root/"investigations/evoc_strands"
sys.path[:0]=[str(study),str(root/'code/core')]
import verify
sys.path.insert(0,str(study))
out=Path("verification/external/iterations/58/annotation")
out.mkdir(exist_ok=False,parents=True)
source=study/"context.py"
s=source.read_text()
previous=s[:s.index("    # bioframe")]+s[s.index("    onehit="):]
digest=hashlib.sha256(previous.encode()).hexdigest()
assert digest in (root/"logs/evoc_context_part1.log").read_text()
print("Earlier context hash",digest)
(out/"initial.py.source").write_text(previous)
scope={"__name__":"not_main","__file__":str(source)}
exec(compile(previous,str(source),"exec"),scope)
scope.update(OUTPUT=out)
scope["profiles"]()
try:
    scope["annotated"]()
except AttributeError as err:
    assert "strand10" in str(err)
    (out/"failure.log").write_text(traceback.format_exc())
else:
    raise ValueError("Expected gene field failure")
assert (out/"alternative_profiles.tsv").read_bytes()==(study/"results/alternative_profiles.tsv").read_bytes()
# One identity per evaluated sample and rule. Rightmost column
# is the sequence stratum for exact gene or neighboring-CG pairs.
def record(group,method,screen,sex,i,sign=None,strata=None):
    a=[i]
    if sign is not None:a.append(sign[i])
    if strata is not None:a.append(strata[i])
    signatures.append((group,method,screen,sex,hashlib.sha256(np.column_stack(a).astype('<i4').tobytes()).hexdigest()))
def capture(group,method,coef,screen,sex,b):
    identities.append((group,method,coef,screen,sex))
    moments.append(b.copy())
src=study/"specificity.py"
body=src.read_text()
for old,new in [
 ("key=(group,method,coefficient)","capture(group,method,coefficient,screen,sex,moments)\n            key=(group,method,coefficient)"),
 ("columns=[SCORES.index(k) for k in variables]","record(group,name,screen,sex,use)\n                        columns=[SCORES.index(k) for k in variables]"),
 ("loc=np.flatnonzero(base&(sgn!=0))","loc=np.flatnonzero(base&(sgn!=0))\n                    record(group,kind,screen,sex,loc,sgn)"),
 ("direct=matches(words0,sgn,incl,data,ch)","record(group,tag,screen,sex,np.flatnonzero(incl&(sgn!=0)),sgn,words0)\n                        direct=matches(words0,sgn,incl,data,ch)")]:
    assert body.count(old)==1
    body=body.replace(old,new)
scope={"__name__":"selection","__file__":str(src),"record":record,"capture":capture}
exec(compile(body,str(src),"exec"),scope)
scope.update(write=lambda *args,**kw: None)
series=scope["load"]()
for mode in ["slopes","sides","other"]:
    signatures=[];moments=[];identities=[]
    scope["fit"](series,mode)
    pd.DataFrame(signatures,columns=["group","method","screen","sex","sha"]).to_csv(out/(mode+"_membership.tsv"),sep="\t",index=False)
    pd.DataFrame(identities,columns=["group","method","coef","screen","sex"]).to_csv(out/(mode+"_identities.tsv"),sep="\t",index=False)
    np.save(out/(mode+"_moments.npy"),np.stack(moments))
    print(mode,len(signatures),len(identities))
