"""From research/R with Astra Python -B.
Use retained score and assay tables for a separate unrounded replay.
All scientific writes are directed into isolated destinations.
"""
from pathlib import Path
import sys,shutil
import pyarrow
pyarrow.set_cpu_count(1)
pyarrow.set_io_thread_count(1)
study=Path("../reviews/opus_audit/snp_blocks")
out=Path("verification/rna/iterations/67_effects")
out.mkdir(exist_ok=False)
for name in ["window_genotype_tests.tsv.gz","cohort_dose_differences.tsv.gz","flox_cre_atac.tsv","windows.tsv.gz"]:
    shutil.copyfile(study/"results"/name,out/name)
for script in ("code/impact.py","code/atacmut1_checks.py","verify/code/quick_checks.py",
               "verify/code/atac_structure.py","code/mixture_atacmut1.py",
               "verify/code/ub_core_peaks.py","verify/code/diffbind_share.py"):
    print(script,flush=True)
    text=(study/script).read_text()
    text=text.replace('float_format="%.4g"','float_format="%.17g"').replace('float_format="%.5g"','float_format="%.17g"').replace('float_format="%.3g"','float_format="%.17g"')
    sys.argv=[script,str(out)]
    if script.endswith("atac_structure.py"):
        text=text.replace('"results/atac_sensitivity_recomputed.tsv.gz"',repr(str(study/"verify/results/atac_sensitivity_recomputed.tsv.gz")))
        text=text.replace('"results/atac_loo_positions.tsv"',repr(str(out/"atac_loo_positions.tsv")))
        text+='\npd.DataFrame(rows).to_csv('+repr(str(out/"loo.tsv"))+',sep="\\t",index=False,float_format="%.17g")\n'
    if script.endswith("mixture_atacmut1.py"):
        sys.argv=[script,str(out/"windows.tsv.gz"),str(out/"atac_mixture_nnls.tsv")]
        text=text.replace("rows = []","rows = []\nweights=[]")
        text=text.replace("    top = sorted",'''    weights.extend([(target,c,float(v)) for c,v in zip(cands,w)])
    top = sorted''')
        text+='\npd.DataFrame(weights,columns=["target","candidate","weight"]).to_csv('+repr(str(out/"nnls_weights.tsv"))+',sep="\\t",index=False,float_format="%.17g")\n'
    if script.endswith("ub_core_peaks.py"):
        sys.argv=[script,str(out/"ub_core_peaks.tsv")]
    if script.endswith("diffbind_share.py"):
        text=text.replace("parts = []","parts = []\nall_draws=[]")
        text=text.replace("            u += pick.up","            all_draws.append((lo,hi,_,r.mb,pick.chrom,pick.mb))\n            u += pick.up")
        text+='\npd.DataFrame(all_draws,columns=["lo","hi","draw","source_mb","chrom","mb"]).to_csv(out/"draws.tsv.gz",sep="\\t",index=False)\n'
    exec(compile(text,script,"exec"),{"__name__":"__main__"})
