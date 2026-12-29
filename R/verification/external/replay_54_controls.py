# Astra Python, from research/R. The archived assay code reads only
# local sources. Each stage below receives a new destination.
from pathlib import Path
import sys,hashlib,traceback,os
import numpy as np,pandas as pd
src=Path("../reviews/strand_biology").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
data=work/"retained/strand_biology"
out=Path("verification/external/iterations/54enzyme/controls").resolve()
out.mkdir(parents=True,exist_ok=False)
scores=Path("../investigations/nanopore/results/biochemical_scores.tsv.gz").resolve()
genome=work/"reference_data/mm10_full/mm10.fa"
assert (data/"geo/s1_s2.zip").is_file() and (data/"dnmt1.zip").is_file()
sys.path.insert(0,str(src))
# Capture the unrounded data frame at every original TSV export.
original=pd.DataFrame.to_csv
def save(df,path,*args,**kwargs):
    path=Path(path).resolve()
    assert out in path.parents
    q=path.with_suffix(".parquet")
    d=df if kwargs.get("index",True)==False else df.reset_index()
    d.to_parquet(q,index=False)
    original(df,path,*args,**kwargs)
    old=src/path.relative_to(out)
    print(path.name,len(df),"exact archived text",old.read_bytes()==path.read_bytes())
pd.DataFrame.to_csv=save
def run(name,*args):
    file=src/(name+".py")
    print(name,hashlib.sha256(file.read_bytes()).hexdigest())
    sys.argv=[str(file),*map(str,args)]
    body=file.read_text().replace("if not path.exists():","if not path.exists(): raise FileNotFoundError(path)\n    if False:").replace("if not args.archive.exists():","if not args.archive.exists(): raise FileNotFoundError(args.archive)\n    if False:")
    exec(compile(body,str(file),"exec"),{"__name__":"__main__","__file__":str(file)})
try: run("tet_counts_initial",data/"geo",src/"endpoints.tsv",genome,out/"initial")
except ValueError as err:
    (out/"stop.log").write_text(traceback.format_exc())
    assert "Non-CG at reported CG coordinate on 1" in str(err)
else: raise RuntimeError("Expected failed reference assumption")
run("tet_panel",data/"tet/slopes.txt",out/"tet_panel.tsv")
assert (out/"tet_panel.tsv").read_bytes()==(src/"tet_panel.tsv").read_bytes()
run("tet_counts",data/"geo",src/"endpoints.tsv",genome,out/"counts")
run("tet_rates",out/"counts/counts.tsv",out/"tet_panel.tsv",data/"tet/slopes.txt",out/"rates")
run("tet_boundary",data/"geo",src/"endpoints.tsv",genome,out/"counts/counts.tsv",data/"tet/slopes.txt",out/"boundary.tsv")
run("tet_residual",out/"counts/counts.tsv",out/"counts/qc.tsv",out/"residual.tsv")
run("maintenance",data/"dnmt1.zip",scores,out/"dnmt1.tsv")
run("hairpin",data/"controls",src/"hairpin_files.tsv",scores,out/"dnmt1.tsv",out/"hairpin")
run("hairpin_sensitivity",data/"controls",src/"hairpin_files.tsv",scores,out/"hairpin/fits.tsv",out/"hairpin/quality.tsv",out/"balanced")
run("pure_specificity",out/"balanced",scores,out/"dnmt1.tsv",out/"pure_specificity.tsv")
