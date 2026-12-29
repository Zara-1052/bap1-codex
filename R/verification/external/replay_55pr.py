"""Verification only. Replay the final pool-label review on its
recorded Parquet inputs. Capture each discovery design, prediction
and site weight for comparison to R, before the 12-digit handoff.
Run with the astra Python and -B from research/R.
"""
from pathlib import Path
import os
import sys
import gzip
import subprocess
import hashlib
import tempfile

original=Path.cwd().parent
src=original/"reviews/final/pool_relabel.py"
output=Path("verification/external/iterations/55pr").resolve()
output.mkdir(parents=True,exist_ok=True)
runlog=(original/"logs/audit_pool_switch_part1.log").read_text()
for p in (src,original/"investigations/acquisition/stratified.py"):
    h=hashlib.sha256(p.read_bytes()).hexdigest()
    print(p.name,h,flush=True)
    assert h in runlog
program=src.read_text()
def substitute(before,after):
    global program
    assert program.count(before)==1,before
    program=program.replace(before,after)

substitute("INV=HERE.parents[1]/'investigations'","INV=Path(os.environ['RESEARCH'])/'investigations'")
# All outputs in the source use HERE. Keep its temporary files private.
substitute("HERE=Path(__file__).resolve().parent","HERE=Path(os.environ['RESULTS'])")
substitute("            for alt in BINARY:", '''            np.savez_compressed(HERE/f'bin_{e}{a}_{word(flags)}.npz',
                    rows=x.index.to_numpy()[choose].astype("i4")+1,arm=arm.astype("i4"),cells=bins.astype("i4")+1,
                    mass=weights,discovery=discovery.astype("i4")+1)
            for alt in BINARY:''')
substitute("            both=(v.k4&v.ring).to_numpy()",'''            np.savez_compressed(HERE/f'normal_{e}{a}_{f0}{f1}.npz',predictions=pred,
                        discovery=discovery.astype("i4")+1,targets=cal_options.astype("i4")+1,
                        rows=v.index.to_numpy().astype("i4")+1)
            both=(v.k4&v.ring).to_numpy()''')
substitute("                    for change in [0,1]:",'''                    np.savez_compressed(HERE/f'weight_{e}{a}_{f0}{f1}_{s}_{ad}.npz',
                         weights=weights,features=features,cells=strata(p).astype("i4")+1,case=both[use],
                         rows=x.index.to_numpy().astype("i4")+1)
                    for change in [0,1]:''')
substitute("    if arg.method in ['simple','both']: simple(grid)",'''    for chrom in CHROM:
        block=grid.loc[grid.chrom==chrom]
        fields=[f"{kind}{j}" for kind in ["total","hmc","mc","cov"] for j in range(16)]
        names=["start",*fields,*SEQUENCE,*ASSAYS]
        np.savez_compressed(HERE/f"grid_{chrom}.npz",columns=names,values=block[names].to_numpy(float))
    if arg.method in ['simple','both']: simple(grid)''')
scratch=Path(os.environ.get("TMPDIR","/data2/bap1-r/work/core"))
assert scratch.resolve().is_relative_to(Path("/data2/bap1-r"))
private=Path(tempfile.mkdtemp(dir=scratch,prefix="label_switch_"))
(private/"pool_relabel.py").write_text(program)
env=dict(os.environ,RESEARCH=str(original),WORK=os.getenv("BAP1_WORK","/data2/codex/work"),
          MPLCONFIGDIR=str(private),TMPDIR=str(private),XDG_CACHE_HOME=str(private),RESULTS=str(output),
          PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
subprocess.run([sys.executable,"-B","-u","pool_relabel.py","both"],env=env,cwd=private,check=True)
for stage in ("calibrated","binned"):
    for suffix in ("swaps.tsv.gz","assignments.tsv","extremes.tsv"):
        name=stage+"_"+suffix
        def read_bytes(path):
            if path.suffix==".gz":
                with gzip.open(path,"rb") as f:return f.read()
            return path.read_bytes()
        same=read_bytes(src.parent/name)==read_bytes(output/name)
        print(name,"same uncompressed content",same,flush=True)
        assert same
