"""From research/R   astra Python -B verification/rna/replay_61ah.py
Recover the version with a Boolean addition error by its logged SHA-256.
Only the five table-producing calls inside study() run. All writes go to a
separate directory, with the original data paths used for reading only.
"""
from pathlib import Path
import os, sys, hashlib, types
study = Path("../investigations/state_mixture").resolve()
work = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(study.parents[1]),SB=str(work/"retained/state_mixture"))
sys.dont_write_bytecode = True
sys.path.insert(0,str(study/"code"))
current=(study/"code/opposite.py").read_text()
s=current[:current.index("    # With a missing")]+current[current.index("    return dict(early_max_a="):]
old=s.replace("int(n_opposed)","int(younger.opposed.sum())").replace("opposed=bool(r<1 and s>1)",
                                                                "opposed=(r<1 and s>1)")
for version,source in [(2,old),(3,current)]:
    digest=hashlib.sha256(source.encode()).hexdigest()
    assert digest+"  code/opposite.py" in (study/f"logs/opposite_{version}.log").read_text()
    print(version,digest)
dest=Path("verification/rna/iterations/61/opposite_boolean")
dest.mkdir(parents=True,exist_ok=True)
def write(frame,name):
    frame.to_csv(dest/name,sep="\t",index=False,float_format="%.12g",na_rep="NA")
    print(name,len(frame),flush=True)
module=types.ModuleType("opposite_boolean")
exec(compile(old,"opposite_boolean.py","exec"),module.__dict__)
module.write=write
module.study()
