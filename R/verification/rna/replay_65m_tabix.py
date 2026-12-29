"""Run under astra from research/R, python -B verification/rna/replay_65m_tabix.py.
Rerun verification v5 from the eight independent Tabix sources on disk.
The second pass changes only the depth definition,
from num_total to num_modC + num_C. Keep both scratch count products.
"""
import os,sys,hashlib
from pathlib import Path
import pandas as pd

root=Path("../reviews/opus_audit/meth_result4/verify").resolve()
program=root/"code/v5_island_tss_counts.py"
archive=root/"results/v5_island_tss_testability.tsv"
output=Path(os.environ.get("METH4_REPLAY","verification/rna/iterations/65_context")).resolve()
source=program.read_text()
print(program,hashlib.sha256(source.encode()).hexdigest(),flush=True)
for label,depth in [("v5","int(f[6])"),("v5_classified","int(f[2])+int(f[5])")]:
    dest=output/label
    dest.mkdir(exist_ok=False,parents=True)
    code=source.replace("/data2/codex/work/scratch/opus_audit/meth_result4_verify",str(dest))
    code=code.replace("/data2/codex/research/reviews/opus_audit/meth_result4/verify/results",str(dest))
    assert 'depth[p][j] = int(f[6])' in code
    code=code.replace('depth[p][j] = int(f[6])','depth[p][j] = '+depth)
    assert 'OUT = "'+str(dest)+'"' in code and 'SCR = "'+str(dest)+'"' in code
    print(label,depth,flush=True)
    exec(compile(code,"<isolated v5 "+label+">","exec"),dict(__name__="__main__",__file__=str(program)))
    if label=="v5":
        pd.testing.assert_frame_equal(pd.read_csv(archive,sep="\t"),
                                      pd.read_csv(dest/archive.name,sep="\t"),check_exact=True)
        print("Historical v5 summaries exactly reproduced",flush=True)
    print("Saved",label,dest,flush=True)
