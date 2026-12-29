"""Expose the historical exon-control design and numerical residual.
From research/R run with astra Python, PYTHONDONTWRITEBYTECODE=1 and
TMPDIR set to the private workspace. No original table writes remain.
"""
from pathlib import Path
import sys, os
from types import ModuleType
import numpy as np

sys.dont_write_bytecode = True
study = Path("../investigations/perturbation_rna").resolve()
temporary = Path(os.environ["TMPDIR"])/"observe_16t"
temporary.mkdir(exist_ok=False)
out = Path("verification/rna/reference_16t")
out.mkdir(exist_ok=False)
sys.path.insert(0,str(study))
program = (study/"aggregate_summary.py").read_text().split("def main()")[0]
program = program.replace("                        residual= residual - X.to_numpy()",'''                        if feature=="exon_union":
                            capture(stage,a.gid,X,residual)
                        residual= residual - X.to_numpy()''')
program = program.replace('                        residual["block"]=a.block','''                        if feature=="exon_union":
                            verify(stage,residual)
                        residual["block"]=a.block''')
assert ".to_csv(" not in program and program.count("capture(")==1
path = temporary/"check_design.py"
path.write_text(program)
module = ModuleType("check_design")
module.__file__ = str(path)
exec(compile(program,str(path),"exec"),module.__dict__)
module.OUT = study/"results"
module.block_resample = lambda *args: (np.nan,np.nan)
def capture(stage,ids,x,y):
    print(stage,"design",x.shape,"outcomes",y.shape,flush=True)
    np.save(out/(stage+"_x.npy"),x.to_numpy())
    np.save(out/(stage+"_y.npy"),y.to_numpy())
    (out/(stage+"_ids.txt")).write_text("\n".join(ids)+"\n")
def verify(stage,residual):
    np.save(out/(stage+"_residual.npy"),residual.to_numpy())
module.capture = capture
module.verify = verify
module.direct_bap1(module.common())
