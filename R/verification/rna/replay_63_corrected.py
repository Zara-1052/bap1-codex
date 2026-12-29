"""Run with astra python from research/R after replay_63_full.py.
Intervene only on the control membership and the interpretation of
Ctrl3's discordance with an assumed genotype. Verify all propagated
changes against the original implementation, retaining both versions.
"""
from pathlib import Path
import shutil
src=Path("../reviews/opus_audit/genotype_sweep_chromatin")
out=Path("verification/rna/iterations/63_recorded_full")
out.mkdir(exist_ok=False)
for name in ["libraries","calibration","bam_counts","parquet_counts","bigwig_counts","fastq_counts"]:
    shutil.copyfile(src/(name+".tsv"),out/(name+".tsv"))
code=(src/"analyze.py").read_text()
code=code.replace("OUT = Path(__file__).resolve().parent",f"OUT = Path({str(out)!r})")
code=code.replace('float_format="%.4g"','float_format="%.17g"')
code=code.replace('cur = cur.join(cre_calls(df, flagged))',
                  'cur = cur.join(cre_calls(df, flagged | {"H2AK119ubLateCtrl3"}))')
code=code.replace('        new = documented |','''        cur.loc[cur.library == "H2AK119ubLateCtrl3","verdict"] = "recorded_cre_positive_intact_control"
        new = documented |''')
code=code.replace("    ag = animal_groups(cur)",'''    cre_calls(df,flagged).sort_index().to_csv(OUT / "all_markers.tsv",sep="\\t",float_format="%.17g",index=False)
    ag = animal_groups(cur)''')
assert "Path(__file__)" not in code
exec(compile(code,"analyze_recorded.py","exec"),{"__name__":"__main__"})
