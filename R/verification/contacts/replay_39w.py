"""Read-only source replay of both removed arrays for 39w.
Run under astra with ZHAO_REPLAY set to the fresh scratch directory.
Each independent lane writes only into its own new folder.
"""
import os,hashlib,sys,subprocess,shutil
from pathlib import Path
base=Path(os.environ["ZHAO_REPLAY"]).resolve()
study=Path("../reviews/opus_audit/astra_trans").resolve()
lane=os.environ["ZHAO_LANE"]
first,age=lane.split("_")
target=base/lane
target.mkdir(parents=True,exist_ok=False)
part=0 if age=="A" else 1
names=[f"{stage}_{group}_M{i}" for stage in ("P13","adult") for group in ("ctrl","mut") for i in (1,2,3)]
if first=="counts":
    script=study/"code/counts.py"
    names+=["adult_ctrl_M2_ds_to_M1","adult_ctrl_M3_ds_to_M1"]
    args=[study/"results/windows.tsv",target,"1",",".join(names[part::2])]
elif first=="acc":
    script=study/"verify/code/accumulate.py"
    args=[target]+[n.replace("_","/",1) for n in names[part::2]]
else:
    raise ValueError(lane)
print(script,hashlib.sha256(script.read_bytes()).hexdigest(),args,flush=True)
source=target/script.name
shutil.copyfile(script,source)
subprocess.run([sys.executable,"-I","-u",source,*args],cwd=target,check=True)
for f in sorted(target.glob("*.npz")):
    print(f.name,f.stat().st_size,hashlib.sha256(f.read_bytes()).hexdigest())
