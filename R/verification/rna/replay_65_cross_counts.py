"""Astra Python -B from research/R. Redirect all writes to independent count results."""
from pathlib import Path
import os,sys
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
source = Path("../reviews/opus_audit/crossmark_diffbind")
root = Path("verification/rna/iterations/65_cross")
branch = sys.argv[1]
out = root/branch
out.mkdir(parents=True,exist_ok=False)
os.environ["MPLCONFIGDIR"]=str(Path(os.environ["TMPDIR"])/"histone65_mpl")
if branch=="review":
    path=source/"verify/code/recount.py"
    code=path.read_text()
    sys.argv=[str(path),str(out)]
    assert 'OUT = Path(sys.argv[1])' in code
    exec(compile(code,str(path),"exec"),dict(__name__="__main__"))
elif branch in ("part1","part2","part3"):
    (out/"results").mkdir()
    (out/"scratch").mkdir()
    path=source/"code/count_fragments.py"
    code=path.read_text().replace("HERE = Path(__file__).resolve().parents[1]","HERE = destination")
    code=code.replace('SCRATCH = Path("/data2/codex/work/scratch/opus_audit/crossmark_diffbind")','SCRATCH = destination/"scratch"')
    assert "/data2/codex/work/scratch/" not in code and "__file__" not in code
    env=dict(__name__="count_replay",destination=out)
    exec(compile(code,str(path),"exec"),env)
    registry=env["libraries"]()
    i=(int(branch[-1])-1)*10
    env["libraries"]=lambda: registry.iloc[i:i+10].copy()
    env["main"]()
elif branch=="audit":
    import pandas as pd
    for sub in ("results","scratch"):
        (out/sub).mkdir()
        for old in (root/"part1"/sub).iterdir():
            parts=[pd.read_table(root/part/sub/old.name) for part in ("part1","part2","part3")]
            if old.name=="library_sizes.tsv":
                merged=pd.concat(parts,ignore_index=True)
            elif old.name=="bins_15kb.tsv.gz":
                merged=pd.concat(parts,axis=1)
            else:
                assert all(parts[0].iloc[:,:4].equals(d.iloc[:,:4]) for d in parts)
                merged=pd.concat([parts[0]]+[d.iloc[:,4:] for d in parts[1:]],axis=1)
            merged.to_csv(out/sub/old.name,sep="\t",index=False)
else:
    raise ValueError("Choose audit or review")
