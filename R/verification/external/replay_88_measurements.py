# Original model replays for full-precision comparison, including
# the three historical stops and both figure releases. Inputs are
# read in place, isolated mutable destinations are always fresh.
from pathlib import Path
import sys, os, shutil, hashlib, gzip, traceback
import numpy as np, pandas as pd
root=Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=os.getenv("BAP1_WORK","/data2/codex/work"),
                  MPLBACKEND="Agg",PYTHONDONTWRITEBYTECODE="1")
src=root/"reviews/synthesis_maturation"
out=Path("verification/external/iterations/88/audit").resolve()
out.mkdir(parents=True,exist_ok=False)
sys.path.insert(0,str(src/"code"))
import model
retained=model.KEEP
def new(name):
    folder=out/name
    model.BASE=folder
    model.OUT=folder/"results"
    model.KEEP=retained
    for n in ["results","raw","figures"]:
        (folder/n).mkdir(parents=True,exist_ok=False)
def capture(data,name):
    d=pd.DataFrame(data)
    assert len(d)>0
    d.to_parquet(model.BASE/"raw"/(name.split('.')[0]+".parquet"),index=False)
    d.to_csv(model.OUT/name,sep="\t",index=False,float_format="%.11g",na_rep="NA")
    old=src/"results"/name
    content=lambda f:gzip.open(f,"rb").read() if f.suffix==".gz" else f.read_bytes()
    print(name,len(d),"exact historical text",content(old)==content(model.OUT/name))
    return d
model.write=capture
def run(path,*args):
    path=src/path
    print(path,hashlib.sha256(path.read_bytes()).hexdigest())
    sys.argv=[str(path),*args]
    body=path.read_text()
    if path.stem in ["figure","plot_initial"]:
        # Record the original positions before plotting, including
        # interval endpoints and individual-sample jitter.
        body=body.replace("    plt.close(fig)",'''    coords=[]
    for j,ax in enumerate(axes):
        for line in ax.lines:
            for xx,yy in line.get_xydata():
                coords.append((j,xx,yy))
    pd.DataFrame(coords,columns=["panel","x","y"]).to_csv(BASE/"points.tsv",sep="\\t",index=False)
    plt.close(fig)''')
    if path.stem=="pairs":
        body=body.replace("def compare(df,code):","def compare(df,code):\n    df.to_parquet(BASE/'raw'/(code+'_paired_sites.parquet'),index=False)")
    exec(compile(body,str(path),"exec"),dict(__file__=str(model.BASE/"code"/path.name),__name__="__main__"))
for attempt,expected in [("cg_initial","(1362577,), (1362579,)"),("compare_cg_initial","has no attribute 'mean'"),
                         ("compare_cg_columns","Bootstrap without arm w11F, c12_depth5, ring")]:
    new(attempt)
    if attempt=="cg_initial":
        model.KEEP=model.BASE/"raw"
    try:
        run("logs/"+attempt+".py","cg")
    except Exception as err:
        (model.BASE/"stop.log").write_text(traceback.format_exc())
        print("Captured",repr(err))
        assert expected in str(err),repr(err)
    else:
        raise RuntimeError("Expected failure at "+attempt)
new("complete")
import compare
np.save(model.BASE/"draws.npy",compare.BOOT.astype(np.int32))
for assay in ["cg","cac"]:
    run("code/compare.py",assay)
for stage in ["interaction","conditional","recount","register","export","figure","check_windows","verify"]:
    run("code/"+stage+".py")
assert (model.BASE/"figures/normal_gap.png").read_bytes()==(src/"figures/normal_gap.png").read_bytes()
new("older")
for name in ["extended_levels.tsv","extended_sums.tsv.gz","extended_bounds.tsv"]:
    shutil.copyfile(out/"complete/results"/name,model.OUT/name)
run("logs/plot_initial.py")
print("Model, releases and selected checks complete")
