# From research/R, after export_65gg18e.R. Use one BLAS thread.
# /data2/codex/work/environments/astra/bin/python -B verification/rna/check_65gg18e.py
# Check the six R-defined likelihood fits against a separate direct
# implementation and distinguish the original reimported matrix.
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

out=Path("verification/rna")
folder=out/"iterations/gst"
fit=Path("65_gst_genes/historical")
message=(Path("../reviews/audit_methylation")/"models_initial_failure.log").read_text().splitlines()
assert any("opt.success or np.max(abs(opt.jac))<1e-4" in s for s in message)
error=message[-1].removeprefix("AssertionError: ")
def read(path):
    return pd.read_table(path,float_precision="round_trip")
values=read(fit/"solver_guard.tsv")
parameters=read(fit/"solver_coefficients.tsv")
affected=read(fit/"solver_order_changes.tsv")
checks=[]
for name in ("baseline_hmc","baseline_K119ub","both"):
    d=read(folder/"solver_guard"/f"{name}.tsv.gz")
    archived=read(folder/"gene_models"/f"{name}_fit.tsv.gz")
    original=np.load(folder/"gene_models"/f"{name}_matrix.npy")
    order="C" if original.shape[1]==2 else "F"
    design=np.array(d.iloc[:,3:],order=order)
    assert np.allclose(design,original,rtol=1e-12,atol=1e-12)
    assert list(d.gene)==list(archived.gene)
    response=d.positive.to_numpy(float)
    assert np.array_equal(archived.target,response)
    for source,x in [("R",design),("earlier_export",np.array(original,order=order))]:
        def likelihood(beta):
            logit=x@beta
            return np.sum(np.logaddexp(0,logit)-response*logit)
        def gradient(beta):
            return x.T@(expit(x@beta)-response)
        for mode in ("finite_difference","analytic"):
            trial=minimize(likelihood,x0=np.zeros(x.shape[1]),method="BFGS",
                           jac=gradient if mode=="analytic" else None)
            assert trial.success or trial.message==error
            allowed=trial.success or np.abs(trial.jac).max()<1e-4
            sel=lambda m:m.loc[(m.model==name)&(m.derivative==mode)]
            r=sel(values).iloc[0]
            coefficients=sel(parameters)
            largest=np.max(abs(coefficients.beta.values-trial.x))
            fired=trial.success!=r.success or allowed!=r.passes_guard
            activated=x@trial.x
            area=roc_auc_score(response,activated)
            signs=np.count_nonzero((activated>=0)!=(d.native_score>=0))
            rank=rankdata(activated)
            current=rankdata(d.native_score)
            changed=rank!=current
            if source=="R":
                assert not fired and trial.message==r.message
                assert trial.nit==r.iterations and trial.nfev==r.evaluations
                assert np.array_equal(coefficients.beta.values,trial.x)
                assert np.array_equal(coefficients.solver_gradient.values,trial.jac)
                assert np.array_equal(coefficients.analytic_gradient.values,gradient(trial.x))
                assert abs(area-r.auc)<1e-12 and signs==r.changed_half_probability
                assert np.array_equal(d.gene[changed].values,sel(affected).gene.values)
                assert np.array_equal(activated[changed],sel(affected).score.values)
                assert np.array_equal(rank[changed],sel(affected)["rank"].values)
            checks.append(dict(model=name,derivative=mode,input=source,rows=len(d),success=trial.success,
                exceeds_bound=not allowed,different_decision=fired,raw_design_max_gap=abs(x-design).max(),
                max_coefficient_gap=largest,auc=area,auc_minus_glm=area-r.glm_auc,
                threshold_changes=signs,rank_changes=changed.sum(),changed_positive=int(response[changed].sum()),
                max_gradient=abs(trial.jac).max(),max_analytic=abs(gradient(trial.x)).max()))
evidence=pd.DataFrame(checks)
print(evidence[["model","derivative","input","success","exceeds_bound","different_decision","raw_design_max_gap","auc_minus_glm","rank_changes"]].to_string(index=False))
evidence.to_csv(out/"65gg18e.tsv",sep="\t",index=False)
