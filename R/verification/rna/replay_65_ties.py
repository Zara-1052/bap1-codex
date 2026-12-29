"""Astra Python -B from research/R. Preserve grouping under different hash traversal orders."""
from pathlib import Path
import sys,subprocess,os
import pandas as pd
path = Path("../reviews/opus_audit/diffbind_runs/verify/code/v_may_partition.py")
out = Path("verification/rna/iterations/65_partitions/seed_order")
out.mkdir(exist_ok=False)
body = path.read_text()
line='    X = np.log2(C.loc[ov.cid_c.values, libs].values+1)'
assert body.count(line)==1
probe="""    if mark=="H3K27me3":
        print("wid16341",int(ov.loc[ov.wid==16341,"cid_c"].iloc[0]),flush=True)
"""
code = body.replace(line,probe+line)
observed = set()
rows = []
for seed in range(12):
    env = dict(os.environ,PYTHONHASHSEED=str(seed),MPLCONFIGDIR=str(Path(os.environ["TMPDIR"])/"histone65_mpl"))
    fname=out/f"groups_{seed}.tsv"
    rerun=subprocess.run([sys.executable,"-B","-c",code,str(fname)],env=env,capture_output=True,text=True,check=True)
    text=rerun.stdout
    (out/f"run_{seed}.log").write_text(text)
    parent=int(next(z.split()[1] for z in text.splitlines() if z.startswith("wid16341")))
    observed.add(parent)
    print("hash seed",seed,"parent",parent,flush=True)
    rows.append(dict(seed=seed,parent=parent))
    if len(observed)==2:break
pd.DataFrame(rows).to_csv(out/"assignments.tsv",index=False,sep="\t")
