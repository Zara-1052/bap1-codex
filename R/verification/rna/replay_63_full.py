"""From research/R with the Astra Python using -B.
Collect unrounded tables and the reference exclusions independently.
The original function main() writes only to OUT. Redirect it before
calling and retain all historical references as read-only inputs.
"""
from pathlib import Path
import shutil
import hashlib
import sys

src=Path("../reviews/opus_audit/genotype_sweep_chromatin")
dest=Path("verification/rna/iterations/63_original_full")
dest.mkdir(exist_ok=False)
for name in ["libraries","calibration","bam_counts","parquet_counts","bigwig_counts","fastq_counts"]:
    shutil.copyfile(src/(name+".tsv"),dest/(name+".tsv"))
for name in ("analyze","ring1b_pooled","fastq_compare","swap_retention"):
    path=src/(name+".py")
    print(path,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    code=path.read_text().replace("OUT = Path(__file__).resolve().parent",f"OUT = Path({str(dest)!r})")
    assert 'OUT = Path(' in code and 'Path(__file__)' not in code
    code=code.replace('float_format="%.4g"','float_format="%.17g"')
    if name=="analyze":
        code=code.replace('        new = documented |', '''        cur.to_csv(OUT / f"round{it}.tsv",sep="\\t",index=False,float_format="%.17g")
        new = documented |''')
        code=code.replace('    for fl in ["A", "B"]:\n        od[', '''    od.to_csv(OUT / "phi.tsv",sep="\\t",index=False,float_format="%.17g")
    for fl in ["A", "B"]:
        od[''')
    exec(compile(code.replace("sys.exit(main())","main()"),str(path),"exec"),{"__name__":"__main__"})
