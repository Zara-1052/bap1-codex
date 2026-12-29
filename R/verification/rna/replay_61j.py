"""From research/R with astra Python   python -B verification/rna/replay_61j.py
Read-only reconstruction of the two failed validations, plus unrounded design
matrices for the 63 settings. Assert archived SHA-256 before running each body.
"""
from pathlib import Path
import hashlib, os, sys, types, traceback
import numpy as np
import pandas as pd

study = Path("../investigations/state_mixture").resolve()
code = study / "code"
dest = Path("verification/rna").resolve()
work = Path(os.environ.get("BAP1_WORK", "/data2/codex/work"))
os.environ.update(WORK=str(work),RESEARCH=str(study.parents[1]),SB=str(work/"retained/state_mixture"))
sys.dont_write_bytecode = True
sys.path.insert(0,str(code))
import common, model, feasible, diagnose
# Preload the archived input tables once, then isolate all possible history writes.
model.read_values()
common.OUT = dest / "history_61"
common.F = common.OUT
common.OUT.mkdir(exist_ok=True)
history = []
for table in ["feasible_1","feasible_2","diagnose_1","diagnose_2"]:
    log = (study/"logs"/(table+".log")).read_text()
    for name in ["effects.py","common.py","model.py","panels.py","diagnose.py"]:
        if "  code/"+name in log:
            expected = next(s.split()[0] for s in log.splitlines() if s.endswith("  code/"+name))
            actual = hashlib.sha256((code/name).read_bytes()).hexdigest()
            print(table,name,expected,actual,flush=True)
            assert actual==expected

text=(code/"feasible.py").read_text()
early=text.replace(", OptimizeWarning\nimport warnings","").replace("ANNOUNCED = False\n","")
early=early[:early.index("    if allow_empty:")]+"""    fun = -f if maximize else f
    result = linprog(fun,A_ub=a,b_ub=np.zeros(len(a)),A_eq=g[None,:],b_eq=[1],
                     bounds=(0,None),method='highs-ds',options=SETTINGS)
    if result.status==2 and allow_empty:
        return None
"""+early[early.index("    if not result.success:"):]
for attempt,source in [("feasible_1",early.replace(",tolerance=.0001","")),("feasible_2",early),
                       ("diagnose_1",early),("diagnose_2",text)]:
    digest=hashlib.sha256(source.encode()).hexdigest()
    earlier=(study/"logs"/(attempt+".log")).read_text()
    assert digest+"  code/feasible.py" in earlier
    old=types.ModuleType("feasible")
    exec(compile(source,attempt+".py","exec"),old.__dict__)
    status="passed"
    result={"run":attempt,"sha256":digest}
    if attempt=="diagnose_2":
        old.validate()
        status="validation_only"
    else:
        try:
            if attempt in ("feasible_1","feasible_2"):
                A=old.common_rows(["P63mat","P14diff","Oligo"],"free",True)
                tol=.002 if attempt=="feasible_1" else .0001
                upper,value,_,n=old.max_shift(A,[1.,0.,0.],positive=True,tolerance=tol)
                result.update(dict(bound=upper,attained=value,count=n))
            if attempt.startswith("feasible"):
                old.validate()
            else:
                sys.modules["feasible"]=old
                isolated=types.ModuleType("diagnose")
                exec(compile((code/"diagnose.py").read_text(),"diagnose.py","exec"),isolated.__dict__)
                isolated.run()
        except (AssertionError,RuntimeError) as err:
            traceback.print_exc()
            status=type(err).__name__
            if attempt in ("feasible_1","feasible_2"): assert isinstance(err,AssertionError)
            elif attempt=="diagnose_1":
                assert "HiGHS Status 15" in str(err)
                frame=err.__traceback__
                while frame:
                    values=frame.tb_frame.f_locals
                    if frame.tb_frame.f_code.co_name=="run":
                        result.update(dict(origin=values["base"],fixed=values["fixed"],
                            rule=values["rule"],classes=values["spec"].classes))
                    if frame.tb_frame.f_code.co_name=="minimum":
                        result.update(dict(mid=values["mid"]))
                    if frame.tb_frame.f_code.co_name=="lp":
                        np.savez_compressed(dest/"61_legacy_lp.npz",A=values["a"],
                            f=values["f"],g=values["g"])
                    frame=frame.tb_next
            else: raise
        assert status==dict(feasible_1="AssertionError",feasible_2="passed",diagnose_1="RuntimeError")[attempt]
    result["outcome"]=status
    history.append(result)
    print(result,flush=True)
sys.modules["feasible"]=feasible
pd.DataFrame(history).to_csv(dest/"61_history.tsv",index=False,sep="\t")
arrays={}
for i,spec in enumerate(diagnose.scenario(),1):
    d,v=model.records(spec)
    marker=d.loc[d.kind.ne("target")]
    c=model.class_names(spec.classes)
    prefix=f"s{i}_"
    arrays[prefix+"means"]=d[["base","case","effect","se"]].to_numpy()
    arrays[prefix+"values"]=v
    arrays[prefix+"profile"]=d[c].to_numpy()
    for rule in ["point","marginal","simultaneous"]:
        fit=feasible.System(marker,c,rule=rule)
        arrays[prefix+rule]=fit.coefficients()
    if i==1:
        x=fit.sample()
        arrays["example_x"]=x
        arrays["example_y"]=fit.check(x)
np.savez_compressed(dest/"61_designs.npz",**arrays)
print(i,"unrounded measurement and marker designs")
