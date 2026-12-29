"""python -B verification/external/replay_68no.py
Each earlier report is run in a new private copy. Supplied intermediates
isolate the failure or display step. Fresh R equivalents are separate.
"""
from nano_replay import isolated, output, sys, study, work
import subprocess
import shutil
import os

out=output/"earlier"
out.mkdir(parents=True,exist_ok=True)
mods=("summarize","tails","coordinates","extended_words")
def run(name,args=(),tables=(),failure=None,earlier=True):
    root,env=isolated((*mods,name),tables,(name,) if earlier else ())
    if name=="nested":
        shutil.copyfile(work/"scratch/nanopore/age_sites.npz",root/"age_sites.npz")
    (root/"figures").mkdir()
    command=[sys.executable,"-B",name+".py",*args]
    env["MPLBACKEND"]="Agg"
    x=subprocess.run(command,env=env,cwd=root,capture_output=True,text=True)
    print(name,earlier,x.returncode,x.stderr[-600:],x.stdout[-270:],flush=True)
    if failure:
        assert x.returncode==1 and failure in x.stderr
    else:
        assert x.returncode==0
    return root

root=run("match_orientation",("summary",),("balance_omissions.tsv.gz",))
shutil.copyfile(root/"results/orientation_balance.tsv.gz",out/"orientation_balance.tsv.gz")
run("nested",tables=("age_sites.tsv",),failure="axes don't match array")
run("odds_validation",("validate",),failure="('no cross-chromosome support', -1, 'TM')")
run("odds",("summary",),("odds_omissions.tsv.gz",),failure="name 'omit' is not defined")
run("odds",("validate",),earlier=False)

tables=("balance_direct.tsv","orientation_balance.tsv.gz","core_slopes.tsv.gz")
root=run("figures",tables=tables)
for name in ("composition","orientation"):
    file=name+"_figure.tsv"
    assert (root/"results"/file).read_bytes()==(study/"results"/file).read_bytes()
    shutil.copyfile(root/"figures"/(name+".pdf"),out/(name+".pdf"))
    print(name,"equal underlying values",flush=True)
inputs=("balance_direct.tsv","balance_bounds.tsv","orientation_balance.tsv.gz","downloads.tsv",
        "archive_sources.tsv","source_files.tsv","ace_sources.tsv","public_totals.tsv","mapping.tsv",
        "rtracklayer.tsv","core_slopes.tsv.gz","laboratory_slopes.tsv.gz","support_slopes.tsv.gz",
        "specificity_slopes.tsv.gz")
run("verify",("all",),inputs,failure="raw.median==raw.reported_median")
run("verify",("all",),inputs,earlier=False)
