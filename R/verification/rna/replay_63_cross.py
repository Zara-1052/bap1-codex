"""From research/R with the Astra Python, after replay_63_corrected.py."""
from pathlib import Path
out=Path("verification/rna/iterations/63_recorded_full")
src=Path("../reviews/opus_audit/genotype_sweep_chromatin/fastq_compare.py")
code=src.read_text().replace("OUT = Path(__file__).resolve().parent",f"OUT = Path({str(out)!r})")
code=code.replace('float_format="%.4g"','float_format="%.17g"')
assert "Path(__file__)" not in code
assert not (out/"fastq_compare.tsv").exists()
exec(compile(code,"fastq_compare.py","exec"),{})
