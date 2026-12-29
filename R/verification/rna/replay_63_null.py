"""Run from research/R with the Astra Python using -B.
The verifier's raw null tables were removed. Regenerate them from
the archived library list, preserving the Python RNG, seed and BAM
reader. Instrument the historical thinning loop to retain each draw.
"""
import csv
import os
from pathlib import Path
import subprocess
import sys

study=Path("../reviews/opus_audit/genotype_sweep_chromatin")
verify=study/"verify"
out=Path("verification/rna/iterations/63_null")
out.mkdir(exist_ok=False)
with (study/"libraries.tsv").open() as f:
    libraries=list(csv.DictReader(f,delimiter="\t"))
src=(verify/"v_atac_null.py").read_text()
# The sole write target is argv[1], redirected to this isolated location.
for mark in ("ATAC","RING1B"):
    files=[x["library"]+"="+x["path"] for x in libraries if x["mark"]==mark and x["source"]=="bam"]
    dest=out/(mark.lower()+"_null.tsv")
    print(mark,len(files),dest,flush=True)
    subprocess.run([sys.executable,"-B","-c",src,str(dest),"3000",*files],check=True)
ifiles=["v_atac_null_thinned.py","v_atac_null_strict.py","v_ring1b_null_analyze.py"]
for name in ifiles:
    src=(verify/name).read_text()
    src=src.replace("/data2/codex/work/scratch/opus_audit/genotype_sweep_chromatin_verify/",str(out)+"/")
    if "thinned" in name:
        src=src.replace("rng = np.random.default_rng(7)",
           'draws=[]\nrng = np.random.default_rng(7)')
        src=src.replace("        for ai, bi, ci, di in zip(a, m1f[idx], c, rf[idx]):",
          "        draws.append((label,rep,idx,a,c))\n        for ai, bi, ci, di in zip(a, m1f[idx], c, rf[idx]):",1)
        src+='\nwith open('+repr(str(out/'draws.tsv'))+', "w") as stream:\n'
        src+='    print("set","rep","locus","a","c",sep="\\t",file=stream)\n'
        src+='    for label,rep,idx,a,c in draws:\n        for i,x,y in zip(idx,a,c): print(label,rep,i,x,y,sep="\\t",file=stream)\n'
    print(name,flush=True)
    subprocess.run([sys.executable,"-B","-c",src],check=True)
