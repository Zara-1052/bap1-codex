"""From research/R with astra Python -B. Capture per-bin histograms
and precise chromosome-level fractions for both independent algorithms.
R derives its bins and promoters separately from BAM and GTF.
"""
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys

folder=Path("../reviews/opus_audit/genotype_sweep_chromatin")
out=Path("verification/rna/iterations/63_profiles")
out.mkdir(exist_ok=False)
shutil.copyfile(folder/"libraries.tsv",out/"libraries.tsv")
with (folder/"libraries.tsv").open() as stream:
    entries=list(csv.DictReader(stream,delimiter="\t"))
args=[r["library"]+"="+r["path"] for r in entries if r["source"]=="bam" and
      r["mark"].startswith("H2AZ") and r["stage"]=="P12_early"]
gtf="/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"
for name in ("identity_check","identity_corr","verify/v_h2az_identity","identity_tracks"):
    path=folder/(name+".py")
    print(name,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    source=path.read_text().replace("OUT = Path(__file__).resolve().parent",f"OUT = Path({str(out)!r})")
    source=source.replace('float_format="%.4g"','float_format="%.17g"').replace('float_format="%.4f"','float_format="%.17g"')
    extra=[]
    if name=="identity_check":
        source=source.replace('    rows.append({"library":', '''    np.save(OUT / (r.library+"_chr19.npy"),np.bincount(mids//5000,minlength=61431566//5000+1))
    rows.append({"library":''')
    if name=="verify/v_h2az_identity":
        source=source.replace('        prof[name] =', f'        np.save({str(out)!r}+"/"+name+"_chr11.npy",h.astype(int))\n        prof[name] =')
        source=source.replace('f"{r[k]:.4f}"','f"{r[k]:.17g}"')
        extra=[gtf,str(out/"v_h2az_identity.tsv"),*args]
    assert "Path(__file__)" not in source
    subprocess.run([sys.executable,"-B","-c",source,*extra],check=True)
