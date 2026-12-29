"""From research/R in astra, python -B verification/rna/replay_62q.py.
Replace the two weight readers only. Original inputs, memberships,
measurement arithmetic, intervals and all model parameters are unchanged.
All writes go to verification/rna/62q_replay.
"""
from pathlib import Path
import sys, os
import pandas as pd
research=Path("..").resolve()
os.environ.update(RESEARCH=str(research),REPOS=os.environ.get("BAP1_REPOS","/data2/codex/repos"),
                  WORK=os.environ.get("BAP1_WORK","/data2/codex/work"))
sys.path[0:0]=[str(research/"code/core"),str(research/"reviews/integrated")]
sys.dont_write_bytecode=True
import matched_mixtures as m
output=Path("verification/rna/62q_replay").resolve()
original_parquet=pd.read_parquet
original_read=m.read
def read_parquet(path,*args,**kwargs):
    if Path(path).name=="gain_quadratic_main_weights.parquet":
        return pd.read_csv(output/"main.tsv.gz",sep="\t",float_precision="round_trip")
    return original_parquet(path,*args,**kwargs)
def read(path,*args,**kwargs):
    if Path(path).name=="upward_ub_weights.tsv.gz":
        return pd.read_csv(output/"ub.tsv.gz",sep="\t",float_precision="round_trip")
    return original_read(path,*args,**kwargs)
m.pd.read_parquet=read_parquet
m.read=read
m.HERE=output
m.run()
