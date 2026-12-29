# From research/R with astra Python. The archived matrix and weights
# are supplied exclusively here. Save unrounded diagnostics separately
# from the historical display. No original output directory is writable.
from pathlib import Path
import hashlib, sys, os, gzip
import numpy as np, pandas as pd
base=Path("..").resolve()
review=base/"reviews/synthesis_activity"
code=review/"code"
out=Path("verification/external/iterations/87u/profiles2")
out.mkdir(parents=True,exist_ok=False)
os.environ.update(RESEARCH=str(base),WORK=os.getenv("BAP1_WORK","/data2/codex/work"))
sys.path.insert(0,str(code))
import common
x,m=common.load()
common.load=lambda:(x,m)
common.D=out
common.O=out
def write(rows,name):
    d=pd.DataFrame(rows)
    d.to_parquet(out/(name.split(".")[0]+".parquet"),index=False)
    d.to_csv(out/name,sep="\t",index=False,float_format="%.11g")
    old=review/"results"/name
    read=lambda p:gzip.open(p,"rb").read() if name.endswith(".gz") else p.read_bytes()
    print(name,len(d),"exact text after decompression",read(out/name)==read(old))
    return d
common.write=write
def run(stage,edits=(),**extra):
    p=code/(stage+".py")
    body=p.read_text()
    print(stage,hashlib.sha256(p.read_bytes()).hexdigest())
    for a,b in edits:
        assert body.count(a)==1,a
        body=body.replace(a,b)
    scope=dict(__file__=str(p),__name__="__main__",**extra)
    exec(compile(body,str(p),"exec"),scope)
def savearr(name,data):
    np.savez_compressed(out/(name+".npz"),**data)
def sha_int(mat):
    return hashlib.sha256(mat.astype("<i4").tobytes()).hexdigest()
checks=[]
run("sources")
run("bounds",[("r = limits(x,a,b)","r = limits(x,a,b)\n        checks.append(np.r_[x,a,b,r])")],checks=checks)
np.save(out/"examples.npy",np.array(checks))
run("history")
groups={}
run("curves",[("group=ranks(rank,k)","group=ranks(rank,k)\n                        groups[f'{panel}_{subset}_{age}_{d}']=group.astype('i1')")],groups=groups)
savearr("deciles",groups)
cases={}
run("transfer",[("train=separate(x,challenge,margin)","train=separate(x,challenge,margin)\n        cases_saved[str(margin)]=np.flatnonzero(train)"),
             ("scale=z[train].mean()","scale=z[train].mean()\n                cases_saved[f'{margin}_{age}_{date}']=q.astype('i1')")],cases_saved=cases)
savearr("training",cases)
tiles={}
run("geography",[("tied=scaled(common)","tied=scaled(common)\n                tile[f'{target}_{size}_{shift}']=np.column_stack([g,wa,wb,tied[g]])")],tile=tiles)
savearr("tiles",tiles)
thin=[]
groups={}
run("sensitivity",[("q=ranks(lab,5)","q=ranks(lab,5)\n                groups[f'{score}_{age}_{date}']=q.astype('i1')"),
     ("meta=dict(age=age,target=score,iteration=j,depth=norm,proportion=depth)","meta=dict(age=age,target=score,iteration=j,depth=norm,proportion=depth)\n                    draw_checks.append({**meta,'hash':sha_int(obs)})"),
     ("for sel,valid in choice.items():","for sel,valid in choice.items():\n            groups[sel]=valid.astype('i1')")],
     groups=groups,draw_checks=thin,sha_int=sha_int)
pd.DataFrame(thin).to_csv(out/"thinning_hash.tsv",sep="\t",index=False)
savearr("specificity",groups)
print("Complete")
