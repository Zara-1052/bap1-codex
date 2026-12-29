"""Instrument archived equal-depth simulation in memory for checksums only.
Run from research/R with astra, PYTHONDONTWRITEBYTECODE=1 and private TMPDIR.
"""
import sys,os,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
root = Path("..").resolve()
os.environ.update(RESEARCH=str(root),WORK=str(root.parent/"work"),REPOS=str(root.parent/"repos"))
sys.dont_write_bytecode = True
sys.path[0:0] = [str(root/"investigations/local_rna"),str(root/"code/core")]
import common
def skip_write(df,path,**kwargs):
    assert path.name in ("summit_depth_match.tsv","tile_depth_match.tsv","depth_match_samples.tsv","illustrative_zero_count_power.tsv")
    print("Skipped source output",path.name,len(df))
common.write=skip_write
import depth_match
run=depth_match.run
records=[]
class Draws:
    def __init__(self,rng,population):
        self.rng=rng
        self.population=population
        self.i=0
    def binomial(self,n,p):
        self.i+=1
        result=self.rng.binomial(n,p)
        data=result.astype("<i4").tobytes(order="F")
        records.append(dict(population=self.population,draw=self.i,cells=result.size,
                            count=result.sum(),sha256=hashlib.sha256(data).hexdigest()))
        return result
def observe(count,groups,p,rng):
    return run(count,groups,p,Draws(rng,"summit" if len(count)==1039 else "tile"))
depth_match.run=observe
depth_match.main()
pd.DataFrame(records).to_csv("verification/rna/reference_18q.tsv",sep="\t",index=False)
print(len(records),"independently checked draws")
