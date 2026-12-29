"""From research/R, with the Astra Python and temporary storage in /data2/bap1-r.
Recount the chr8 screen directly from BAMs with the original counting loop.
Neither the R candidates nor the original gene-level allele ratios select these bases.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pysam
from scipy.stats import binomtest

audit=Path("../reviews/opus_audit/snp_blocks")
out=Path("verification/rna/iterations/67_ase_final")
out.mkdir(exist_ok=False)
libraries=pd.read_csv(audit/"results/libraries.tsv",sep="\t").set_index("lib")
start,end=44000000,69000000
reference="/data2/codex/work/reference_data/mm10_full/mm10.fa"
dna=[f"ATACmut{i}" for i in range(2,7)]+[f"Ring1Bmut{i}" for i in range(1,5)]
rna=[f"RNAseqLateMut{i}" for i in range(1,8)]
text=(audit/"code/count_alleles.py").read_text()
# Provide the ordered grid in memory. Record all four DNA alleles in
# addition to REF. Sparse RNA replays use the untouched REF/ALT logic.
text=text.replace('S = np.load(a.sites)','S = supplied')
text=text.replace('bam.fetch(until_eof=True)','bam.fetch("chr8",0,69000000)')
alleles=text.replace('np.add.at(cnt_alt, si[isa], 1)', '''for k,code in enumerate(b"ACGT"):
                np.add.at(all_counts[k],si[base==code],1)''')
alleles=alleles[:alleles.index('    nz = np.flatnonzero')]+'''
    print("DNA",a.bam,stats,flush=True)
main()
'''
with pysam.FastaFile(reference) as handle:
    ref=np.frombuffer(handle.fetch("chr8",start,end).upper().encode(),np.uint8)

def get_dna(lib):
    grid=dict(chrom=["chr8"],ci=np.zeros(end-start,dtype=np.int8),pos0=np.arange(start,end,dtype=np.int32),
              ref=ref,alt=np.zeros(end-start,dtype=np.uint8))
    sys.argv=["count_alleles.py","--sites","all","--bam",libraries.loc[lib,"bam"],"--out","unused","--chunk","40000"]
    store=np.zeros((4,end-start),np.int32)
    exec(compile(alleles,"count_alleles.py","exec"),dict(__name__="replay",supplied=grid,all_counts=store))
    # Write only sparse observations in the independent execution tree.
    i=np.where(store.sum(axis=0)>0)[0]
    np.savez_compressed(out/f"{lib}.npz",pos=i.astype(np.int32),counts=store[:,i])

for lib in dna:
    get_dna(lib)

total=np.zeros((4,end-start),np.int32)
for lib in dna:
    with np.load(out/f"{lib}.npz") as d:
        total[:,d["pos"]]+=d["counts"]
R=np.zeros(end-start,np.int32)
for j,base in enumerate(b"ACGT"):
    mask=ref==base
    R[mask]=total[j,mask]
parts=[]
for j,base in enumerate(b"ACGT"):
    a=total[j]
    i=np.where((ref!=base)&(ref!=78)&(R+a>=10)&(4*a>=R+a))[0]
    parts.append(pd.DataFrame(dict(pos0=i+start,ref=[chr(t) for t in ref[i]],alt=chr(base),dna_ref=R[i],dna_alt=a[i])))
sites=pd.concat(parts).sort_values("pos0").reset_index(drop=True)
assert sites.pos0.is_unique
sites.to_csv(out/"candidates.tsv",sep="\t",index=False)
grid=dict(chrom=["chr8"],ci=np.zeros(len(sites),dtype=np.int8),pos0=sites.pos0.to_numpy(),
          ref=np.array(list(map(ord,sites.ref))),alt=np.array(list(map(ord,sites.alt))))
rows=[]
for lib in rna:
    destination=str(out/f"{lib}.npz")
    sys.argv=["count_alleles.py","--sites","candidates","--bam",libraries.loc[lib,"bam"],"--out",destination,"--chunk","40000"]
    exec(compile(text,"count_alleles.py","exec"),dict(__name__="__main__",supplied=grid))
    x=sites[["pos0","ref","alt"]].copy()
    x["lib"]=lib
    x["rna_ref"]=x["rna_alt"]=0
    with np.load(destination) as d:
        x.loc[d["idx"],"rna_ref"]=d["ref"]
        x.loc[d["idx"],"rna_alt"]=d["alt"]
    rows.append(x)
pd.concat(rows).to_csv(out/"rna.tsv",sep="\t",index=False)

print("Finished independent DNA screen and RNA validation",len(sites),flush=True)
