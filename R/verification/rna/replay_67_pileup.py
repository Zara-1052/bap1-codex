"""From research/R with Astra Python -B.
Reparse candidate pileups on independently selected RNA-informative DNA alleles.
The candidate route has no strain bit counts. Verify depth grouping only.
"""
from pathlib import Path
import io, os, sys, subprocess, gzip
import numpy as np, pandas as pd
import pysam

study=Path("../reviews/opus_audit/snp_blocks")
out=Path("verification/rna/iterations/67_pileup")
out.mkdir(exist_ok=False)
libraries=pd.read_table(study/"results/libraries.tsv")
dna=pd.read_table("verification/rna/iterations/67_ase_final/candidates.tsv")
bed=out/"positions.bed"
dna.assign(chrom="chr8",pos1=dna.pos0+1)[["chrom","pos0","pos1"]].to_csv(bed,header=False,index=False,sep="\t")
source=(study/"verify/code/pileup_count.py").read_text()
samtools="/data2/codex/work/environments/mariner_env/bin/samtools"
original=(study/"verify/code/run_pileups.sh").read_text()
args=original.split('F="')[1].split('"')[0].split()
samples=libraries[libraries.depth=="full"]
flags=[samtools,"mpileup",*args,"-l",str(bed),"-r","chr8:44000001-69000000"]
print(flags,flush=True)
observed=[]
for lib in samples.itertuples():
    f=out/f"{lib.lib}.tsv.gz"
    sys.argv=["pileup_count.py",str(f)]
    task=subprocess.run([*flags,lib.bam],text=True,stdout=subprocess.PIPE,check=True)
    sys.stdin=io.StringIO(task.stdout)
    exec(compile(source,"pileup_count.py","exec"),{})
    data=pd.read_table(f)
    data["lib"]=lib.lib
    observed.append(data)
    print(lib.lib,len(data),flush=True)
all_sites=pd.concat(observed).merge(dna.assign(pos1=dna.pos0+1),on="pos1",validate="many_to_one")
for allele in ["ref","alt"]:
    all_sites["n"+allele]=[row[k] for row,k in zip(all_sites.to_dict("records"),all_sites[allele])]
all_sites["n"]=all_sites.nref+all_sites.nalt
all_sites["noth"]=all_sites[["A","C","G","T"]].sum(axis=1)-all_sites.n
all_sites.drop(columns=["dna_ref","dna_alt","pos0"]).to_csv(out/"counts.tsv",sep="\t",index=False)
with pysam.FastaFile("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa") as fasta:
    dna["labN"]=[fasta.fetch("chr8",int(p),int(p)+1).upper()=="N" for p in dna.pos0]
target=dna[~dna.labN & dna.pos0.between(48000000,68999999) & ~dna.pos0.between(49660000,49834999)]
positions=target.pos0.to_numpy()+1
# Use original held-out depth and pd.cut assignments verbatim.
text=(study/"verify/code/atacmut1_peak_strata.py").read_text()
selection=text[text.index("rows = []"):text.index("    for s, g in x.groupby")]
selection+='''    x["lib"]=lib
    for pos,r in x.iterrows(): rows.append([lib,pos,r.depth_others,str(r.stratum),*q])
'''
D={lib:x.set_index("pos1")[["nalt","n"]] for lib,x in all_sites.groupby("lib")}
env=dict(D=D,allpos=positions,np=np,pd=pd,libs=samples[samples.assay=="ATAC"].lib.tolist())
exec(compile(selection,"atacmut1_peak_strata.py","exec"),env)
pd.DataFrame(env["rows"],columns=["lib","pos1","depth_others","stratum","q25","q75","q95"]).to_csv(out/"strata.tsv",sep="\t",index=False,float_format="%.17g")
print("Finished",len(env["rows"]),"conditional site assignments")
