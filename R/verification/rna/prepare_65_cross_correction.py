"""Supply independently corrected BED counts to the original four model scripts.
From research/R run with Astra Python -B after replay_65_cross_edges.py.
No original study path or scientific R output is used for these corrections."""
from pathlib import Path
import pandas as pd
import shutil
root=Path("verification/rna/iterations/65_cross")
new=root/"corrected"
out=new/"audit/results"
scratch=new/"audit/scratch"
out.mkdir(parents=True,exist_ok=False)
scratch.mkdir(parents=True,exist_ok=False)
(new/"review").mkdir()
lib=pd.read_table(root/"audit/results/library_sizes.tsv")
samples=lib["sample"].tolist()
for q in ("q0","q15"):
    extra=pd.read_table(root/"boundary"/f"{q}.tsv.gz").set_index("peak_id")
    assert extra.index.is_unique and extra.columns.tolist()==samples
    for name in ("inK27ac","inK27me3"):
        file=(Path("results")/f"counts_{name}.tsv.gz" if q=="q15"
              else Path("scratch")/f"counts_{name}_mapq0.tsv.gz")
        counts=pd.read_table(root/"audit"/file).set_index("peak_id")
        counts[samples]=counts[samples]-extra.loc[counts.index,samples]
        assert counts[samples].min().min()>=0
        counts.to_csv(new/"audit"/file,sep="\t")
        if q=="q15": lib[f"in_{name}_q15"]=counts[samples].sum().values
    for key in ("4H","4C"):
        file=f"peakcounts_{key}_{q}.tsv.gz"
        c=pd.read_table(root/"review"/file)
        peaks=c.seqnames+":"+c.start.astype(str)+"-"+c.end.astype(str)
        names=c.columns.intersection(samples)
        assert len(names)==18
        c[names]=c[names].to_numpy()-extra.loc[peaks,names].to_numpy()
        c.to_csv(new/"review"/file,sep="\t",index=False)
lib.to_csv(out/"library_sizes.tsv",sep="\t",index=False)
shutil.copyfile(root/"review/class_counts.tsv",new/"review/class_counts.tsv")
shutil.copyfile(root/"audit/scratch/bins_15kb.tsv.gz",scratch/"bins_15kb.tsv.gz")
bins=pd.read_table(scratch/"bins_15kb.tsv.gz")
quiet=pd.read_table(root/"boundary/quiet.tsv.gz")
totals=bins.loc[quiet.quiet_bed,samples].sum()
totals.rename_axis("sample").rename("quiet").reset_index().to_csv(out/"class_shares_libraries.tsv",sep="\t",index=False)
print(lib[["sample","in_inK27ac_q15","in_inK27me3_q15"]].to_string(index=False))
print("Quiet",totals.to_dict())
