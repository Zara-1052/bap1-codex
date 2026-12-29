"""From research/R with Astra Python -B.
Check RNA qnames and CIGAR placements on independent candidate positions.
Recalculate minimum and maximum distinct-unit counts by dynamic programming.
"""
from pathlib import Path
from bisect import bisect_left
import numpy as np
import pandas as pd
import pysam
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests

reference=Path("../reviews/opus_audit/snp_blocks/results")
tables=Path("67_snp_blocks/tables")
out=Path("verification/rna/iterations/67_units")
out.mkdir(exist_ok=False)
libraries=pd.read_table(reference/"libraries.tsv")
sites=pd.read_table("verification/rna/iterations/67_ase_final/candidates.tsv")
alleles={r.pos0:(r.ref,r.alt) for r in sites.itertuples()}
points=sorted(alleles)
assert len(points)==len(sites)
lab="/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
with pysam.FastaFile(lab) as f:
    masked={p:f.fetch("chr8",p,p+1).upper()=="N" for p in points}
lines=[]
for sample in libraries[libraries.lib.str.startswith("RNAseqLateMut")].itertuples():
    with pysam.AlignmentFile(sample.bam,"rb") as src:
        seen=set()
        for i,read in enumerate(src.fetch("chr8",0,69000000),1):
            if read.flag&3852 or not read.flag&2 or read.mapq<30: continue
            key=(read.reference_start,read.next_reference_start,read.flag&240)
            if key in seen: continue
            seen.add(key)
            j=bisect_left(points,read.reference_start)
            if j==len(points) or points[j]>=read.reference_end: continue
            for query,pos0 in read.get_aligned_pairs(matches_only=True):
                if pos0 not in alleles: continue
                ref,alt=alleles[pos0]
                quality=read.query_qualities[query]
                base=read.query_sequence[query]
                if quality<20 or base not in (ref,alt): continue
                if read.is_read2 and read.next_reference_id==read.reference_id and read.next_reference_start<=pos0<read.next_reference_start+read.query_length: continue
                lines.append((sample.lib,i,read.query_name,read.is_read2,pos0,base,base==alt,quality,masked[pos0],read.cigarstring))
    print(sample.lib,len(lines),flush=True)
events=pd.DataFrame(lines,columns=["lib","alignment","template","second","pos0","base","alt","quality","masked_N","cigar"])
events.to_csv(out/"events.tsv",index=False,sep="\t")
membership=pd.read_table(tables/"ase_site_constraints.tsv")
claimed=pd.read_table(tables/"ase_conditional_members.tsv")
spans=pd.read_table("verification/rna/iterations/67_ase_controls/test.tsv")
results=[]
for start,suffix in [(49,""),(44,"_44_69")]:
    s=membership[membership.start_mb==start]
    d=events.merge(s[["pos0","assignment"]],on="pos0")
    d=d[d.assignment!="excluded"].copy()
    tests=pd.read_table(f"verification/rna/iterations/67_ase_controls/test{suffix}.tsv")
    n=int(tests.span_reads.iloc[0])
    for unit in ("alignment","template"):
        key=["lib",unit]
        grouped=d.groupby(key)
        assert grouped.alt.nunique().max()==1
        definite=d[d.assignment=="included"].drop_duplicates(key)
        units={tuple(x) for x in definite[key].values}
        need=n-int((d.assignment=="included").sum())
        # Enumerate numbers of extra REF observations and their possible
        # distinct-unit contributions. Using a known unit adds no new unit.
        choices={(0,0)}
        for identity,g in d[d.assignment=="unknown"].groupby(key):
            assert not g.alt.any()
            extra=int(identity not in units)
            choices=choices|{(used+i,k+extra) for used,k in choices for i in range(1,len(g)+1) if used+i<=need}
        depths=sorted({k+len(units) for used,k in choices if used==need})
        assert depths==list(range(min(depths),max(depths)+1))
        genes={}
        for gene,m in claimed[claimed.start_mb==start].groupby("gene"):
            unique=d[d.pos0.isin(m.pos0)].drop_duplicates(key)
            if len(unique)>=20:
                genes[gene]=(len(unique),int(unique.alt.sum()))
        print(start,unit,depths,len(genes),flush=True)
        for depth in depths:
            p0=int(definite.alt.sum())/depth
            p=[binomtest(a,m,p0).pvalue for m,a in genes.values()]
            q=multipletests(p,method="fdr_bh")[1]
            for (gene,(m,a)),px,qx in zip(genes.items(),p,q):
                results.append((start,unit,depth,p0,gene,m,a,px,qx,px<.05))
pd.DataFrame(results,columns=["start_mb","unit","n","p0","gene","reads","observed_alt","p","q","nominal"]).to_csv(out/"tests.tsv",index=False,sep="\t",float_format="%.17g")
