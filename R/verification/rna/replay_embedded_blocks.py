"""python -B verification/rna/replay_embedded_blocks.py in astra from research/R.
Replay only the two inspected, version-checked Python here documents.
Select the recorded RNA-specific rows with the documented awk expression.
No transfer commands, BAM processing or other original launches.
"""
from pathlib import Path
import hashlib
import os
import subprocess
import sys
import tempfile
import csv

here = Path.cwd()
output = Path(os.environ.get("RNA_BLOCK_CHECK", "verification/rna/embedded_blocks.tsv"))
replay = Path(tempfile.mkdtemp(prefix="rna_blocks_", dir=os.environ["TMPDIR"]))
source = here.parent
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def fragment(path, version, a, b):
    f = source / path
    if digest(f) != version:
        raise RuntimeError(f"Recheck the source before executing {f}")
    return "\n".join(f.read_text().splitlines()[a-1:b]) + "\n"

def compare(name, a, b):
    x = a.read_bytes()
    y = b.read_bytes()
    if x != y:
        raise RuntimeError(f"{name} differs: {a} and {b}")
    print(name,len(x.splitlines()),"identical lines",digest(a))
    return [name,len(x.splitlines()),len(x),digest(a),digest(b)]

# 1. Keep UBC detection and fraction rules. Substitute only the two
# data roots and pandas import for the earlier shared environment.
study = "investigations/cell_identity"
targets = fragment(study+"/targeted.sh","be5e77b06b76f50f97836549bcd5a926823423fdb5c18d868c98cd36901b8343",7,14)
assert targets.startswith("from reference import *\n")
targets = targets.replace("from reference import *",
       f"from pathlib import Path\nimport pandas as pd\nOUT=Path({str(source/study/'results')!r})\nTMP=Path({str(replay)!r})")
p = replay/"choose_genes.py"
p.write_text(targets)
subprocess.run([sys.executable,"-B",str(p)],check=True,cwd=replay)
work = Path(os.environ.get("BAP1_WORK","/data2/codex/work"))
checks = [compare("nine one-based target rows",replay/"targets",work/"scratch/cell_identity/targets")]
r = here/"15_cell_identity/tables/codetection_targets.tsv"
s = replay/"r_targets"
s.write_text("".join(line.replace("\t"," ")+"\n" for line in r.read_text().splitlines()[1:]))
checks.append(compare("R versus original targets",s,replay/"targets"))

# 2. Reconstruct the complete autosomal feature file in source order.
script = "reviews/opus_audit/gst_young/verify/code/run_featurecounts_p13win.sh"
p13 = fragment(script,"72e2aa2825829c8f1481730dd4ef87a404e271f11072a9ce564b5d5c83d79266",12,20)
old = "/data2/codex/work/scratch/opus_audit/gst_young_verify/p13_windows.saf"
assert p13.count(old)==1
p = replay/"p13_windows.py"
p.write_text(p13.replace(old,str(replay/"p13_windows.saf")))
subprocess.run([sys.executable,"-B",str(p)],check=True,cwd=replay)
chapter = here/"65_gst_young/tables"
checks.append(compare("P13 autosomal SAF",replay/"p13_windows.saf",chapter/"p13_windows.saf"))
folder = Path(os.environ.get("LAB_2","/data2/rs_256"))/"workdir/aligned.aug10/sorted"
names = sorted(str(x) for label in ("250724","250917","260226")
               for x in folder.glob(label+"_*GST-MeCP2*_aligned_reads.bam"))
applied = [x["bam"] for x in csv.DictReader((chapter/"featurecounts_order.tsv").open(),delimiter="\t") if x["p13"]=="TRUE"]
assert len(names)==24 and names==applied
for f,items in (("glob",names),("R_order",applied)):
    (replay/f).write_text("".join(name+"\n" for name in items))
checks.append(compare("24 BAM paths",replay/"glob",replay/"R_order"))

# 3. The second ENA report is retained only after filtering. Replay
# the selector against it, and compare the ordered request strings
# with the independently derived first-report membership in 10a0.
rna = source/"investigations/rna/tables/public_rnaseq_fastq.tsv"
selected = here/"10_rna/tables/public_rnaseq_selected.tsv"
checks.append(compare("ENA rows in archive order",rna,selected))
queries = list(csv.DictReader((here/"10_rna/tables/archive_queries.tsv").open(),delimiter="\t"))
for column,expr in (("biosample_id",'$4=="RNA-Seq"{a=substr($2,5); b=(b?b ",":b) a} END{print b}'),
                    ("sra_id",'NR>1{b=(b?b ",":b) $1} END{print b}')):
    expected = subprocess.check_output(["awk","-F","\t",expr,str(rna)])
    (replay/"requested").write_bytes(expected)
    (replay/"derived").write_text(",".join(x[column] for x in queries)+"\n")
    checks.append(compare(column,replay/"requested",replay/"derived"))
with output.open("x") as f:
    writer = csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow(["comparison","lines","bytes","sha256","reference_sha256"])
    writer.writerows(checks)
print(len(checks),"comparisons saved to",output)
