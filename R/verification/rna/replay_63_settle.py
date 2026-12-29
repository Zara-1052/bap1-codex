"""From research/R with Astra python -B.
The old lab tables survived under fragments_halfpair_superseded.
Remap those inputs and redirect every output before running the
historical pair, retention, scanner and duplicate calculations.
"""
from pathlib import Path
import hashlib
import shutil

study=Path("../reviews/opus_audit/settle_ctrl3")
out=Path("verification/rna/iterations/63_settle")
out.mkdir(exist_ok=False)
shutil.copyfile(study/"ring1b_bam_bap1_counts.tsv",out/"ring1b_bam_bap1_counts.tsv")
for name in ("bap1_floxed_coverage","cre_marker","retention","pair_odds","ring1b_dedup","locus_scan"):
    p=study/(name+".py")
    print(name,hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
    source=p.read_text().replace("Path(__file__).resolve().parent",f"Path({str(out)!r})")
    source=source.replace('"/data2/codex/work/retained/opus/fragments"',
                          '"/data2/codex/work/retained/opus/fragments_halfpair_superseded"')
    source=source.replace('float_format="%.4g"','float_format="%.17g"')
    source=source.replace("sys.exit(main())","main()")
    if name in ("pair_odds","ring1b_dedup"):
        source=source.replace("round(","full_precision(")
        source="def full_precision(x,n): return x\n"+source
    if name=="locus_scan":
        source+='\ndf.to_csv(OUT / "locus_effects.tsv",index=False,sep="\\t",float_format="%.17g")\n'
    assert "Path(__file__)" not in source
    exec(compile(source,str(p),"exec"),{"__name__":"__main__"})
