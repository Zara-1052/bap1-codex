"""Astra python -B verification/rna/replay_94c_gencode.py from research/R.
Recover every TSS and gene assignment in the independent annotation."""
from pathlib import Path
import os
root=Path.cwd()
source=root.parent/"reviews/opus_audit/chipseeker/code/gencode_check.py"
folder=root/"verification/rna/iterations/chipseeker"
input_root=folder/os.environ.get("ANNOTATION_REPLAY","review")
out=folder/os.environ.get("GENCODE_REPLAY","gencode")
out.mkdir(exist_ok=False)
code=source.read_text().replace('Path("/data2/codex/work/scratch/opus_audit/chipseeker")','input_root')
code=code.replace('Path(__file__).resolve().parents[1] / "results"','output_root')
assert "__file__" not in code and "scratch/opus" not in code
intro=code[:code.index("near = bf.overlap")]
first=code[code.index("near = bf.overlap"):code.index("def jack(")]
ns=dict(__name__="verification",input_root=input_root,output_root=out)
exec(compile(intro,str(source),"exec"),ns)
try:
    exec(compile(first.replace(".astype(int)",""),str(source),"exec"),ns)
    raise RuntimeError("Old index failure not reproduced")
except AssertionError as err:
    print("First index failure",repr(err),flush=True)
exec(compile(first,str(source),"exec"),ns)
ns["r"].to_parquet(out/"flags.parquet",index=False)
ns["tss"].to_parquet(out/"tss.parquet",index=False)
ns["genes"].to_parquet(out/"genes.parquet",index=False)
print(len(ns["r"]),"assignments",len(ns["tss"]),"TSSs",len(ns["genes"]),"genes",flush=True)
