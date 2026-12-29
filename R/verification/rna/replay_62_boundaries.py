"""From research/R in astra: python -B verification/rna/replay_62_boundaries.py.
Verify the new count sensitivity. The separate historical replay is untouched.
"""
from pathlib import Path
from fractions import Fraction
import inspect, os, sys, pandas as pd, numpy as np, pysam
root=Path("..").resolve()
ref=root/"reviews/integrated"
tab=Path("62_mixture_critique/tables").resolve()
dest=Path(os.environ.get("DNA_COUNT_REPLAY","verification/rna/iterations/62_count_order")).resolve()
dest.mkdir(exist_ok=False,parents=True)
os.environ.update(RESEARCH=str(root),REPOS=os.environ.get("BAP1_REPOS","/data2/codex/repos"),
                  WORK=os.environ.get("BAP1_WORK","/data2/codex/work"),JOBLIB_MULTIPROCESSING="0")
sys.dont_write_bytecode=True
sys.path[0:0]=[str(root/"code/core"),str(ref)]
import pool_checks as pools
pools.HERE=dest
import sampling
assert sampling.HERE==dest
df=pd.read_csv(tab/"rescreen_boundary_counts.tsv",sep="\t")
libraries=pd.read_csv(tab/"libraries.tsv",sep="\t")
for number,sub in df.groupby("pool"):
    name=libraries.sample_id.iloc[number-1]
    path=Path(os.environ["REPOS"])/("bigwig/quant_CG" if number<=4 else "quant_CG_adult")
    with pysam.TabixFile(str(path/(name+".genome.modc_quant.tsv.gz"))) as f:
        for (c,s),rows in sub.groupby(["chrom","start"]):
            found={}
            for line in f.fetch(c[3:],int(s),int(s+500)):
                fields=line.split("\t")
                pos=int(fields[1])-1
                found[pos]=(int(fields[2]),int(fields[4]),int(fields[2])+int(fields[5]))
            for r in rows.itertuples():
                assert found[r.pos0]==(r.total,r.hmc,r.depth),(r,found.get(r.pos0))
    print(name,len(sub),"individual calls restored from Tabix",flush=True)
# Validate all wire decisions against integer fractions and source labels.
calls={k:g for k,g in df.groupby("index")}
seen={}
for row in pd.read_csv(tab/"rescreen_boundary.tsv",sep="\t").itertuples():
    age,adults=row.screen.split("_")
    young=(int(age)-1,int(age)+1)
    late=tuple(8+pools.PAIRS.index(p) for p in adults.split(","))
    z=calls[row.index]
    def mean(field,ids):
        u=z[z.pool.isin([a+1 for a in ids])]
        assert len(u)==len(ids)*row.n
        return sum(Fraction(int(x),int(d)) for x,d in zip(u[field],u.depth))*100/len(u)
    levels=[mean(f,ids) for f in ["total","hmc"] for ids in (young,late)]
    bins=[int(a//b) for a,b in zip(levels,[10,10,5,5])]
    delta=levels[1]-levels[0]
    assert Fraction(row.fraction)==delta and row.count_gain==(delta>=20)
    assert bins==[row.T12,row.Tadult,row.H12,row.Hadult]
    seen.setdefault((young,late),{})[row.index-1]=(delta>=20,bins,row.chrom,row.start)
print(sum(map(len,seen.values())),"rational decisions verified",flush=True)
normal_write=pools.write
def write(d,path,**kw):
    assert path.parent==dest
    normal_write(d,path,float_format="%.17g")
pools.write=sampling.write=write
ties=set()
def patch_gain(gain,early,adult,lab):
    for i,(kept,bins,c,s) in seen.get((tuple(early),tuple(adult)),{}).items():
        assert lab.chrom.iat[i]==c and lab.start.iat[i]==s
        if gain[i]!=kept and adult in ([8,10],[9,11]):
            code=str(early[0]+1)+str(adult[0]-7)
            ties.add((code,c,s,bool(kept)))
        gain[i]=kept
def patch_bins(k,ix,early,adult):
    for i,(kept,bins,c,s) in seen.get((tuple(early),tuple(adult)),{}).items():
        k[ix==i]=bins
def patch_panel(f):
    for code,c,s,kept in ties:
        j=(f.chrom==c)&(f.start==s)
        assert not f.background[j].any() and (f.loc[j,"gain"+code]!=kept).all()
        f.loc[j,"gain"+code]=kept
        print("Changed",code,c,s,int(j.sum()),"target sites, no uniform sites")
def corrected(fn,module,edits):
    source=inspect.getsource(getattr(module,fn))
    for old,new in edits:
        assert source.count(old)==1
        source=source.replace(old,new)
    exec(compile(source,"<exact integer boundary test>","exec"),module.__dict__)
pools.patch_gain=patch_gain
pools.patch_bins=patch_bins
sampling.patch_panel=patch_panel
corrected("raw",pools,[("    kr,ac=markers","    patch_gain(a,early,adult,lab)\n    kr,ac=markers"),
                       ("    _,b=np.unique","    patch_bins(k,ix,early,adult)\n    _,b=np.unique")])
# The displayed baseline is intentionally changed by correcting these
# decisions, so its original regression test applies only in the first replay.
corrected("run",pools,[("    assert np.isclose(v.loc[v.exclude=='none','diff_T'].item(),-15.0180388512,atol=1.e-6)",
                       "    print('Corrected comparison',v.loc[v.exclude=='none','diff_T'].item())")])
corrected("results",sampling,[("    v,n=evo.percentages(z)","    patch_panel(f)\n    v,n=evo.percentages(z)")])
pools.run()
assert len(ties)==2
sampling.results()
print("Verified new count sensitivity from the 62t3 candidate windows in",dest,flush=True)
