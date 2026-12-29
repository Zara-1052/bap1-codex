# From research/R   /data2/codex/work/environments/astra/bin/python -B verification/rna/read_history_records.py
# Inventory earlier outputs and notes under the listed study paths.
# Read blobs as bytes only. No checkout, index, file changes or commands
# in the original research folder. No reference decisions enter 67p2.
from pathlib import Path
from subprocess import check_output,run,PIPE
from hashlib import sha256
from io import StringIO
import csv
import gzip

def git(*args):
    return ["git","--no-pager","--no-optional-locks","-C","..",*args]

out = Path("verification/rna")
earlier = out / "iterations/history/earlier_snp"
inputs = Path("67_snp_blocks/earlier/observations")
snp = "reviews/opus_audit/snp_blocks/verify/"
paths = [
    "logs/atlas_transfer_note.md", "logs/atlas_cell_transfer.log",
    "reviews/final/rna","reviews/final/histone",
    *("investigations/"+s for s in ("long_genes","composition","rna","cell_identity",
                                     "local_rna","perturbation_rna","state_mixture","granule_dna")),
    *("reviews/"+s for s in ("cell_identity","rna","mixture_critique","integrated",
                              "merged_genes","histone_overlap","gst","age_transfer","audit_methylation")),
    *("reviews/opus_audit/"+s for s in ("snp_blocks","genotype_sweep_chromatin","settle_ctrl3",
       "atac_counts","diffbind_runs","crossmark_diffbind","seacr_adult","meth_result4","meth_result5",
       "gst_scale","gst_runs","gst_young","chipseeker","norm_literature"))]
versions = []
head = check_output(git("ls-tree","-r","HEAD","--",*paths)).decode().splitlines()
now = {line.split("\t")[1]:line.split()[2] for line in head}
requests = []
for row in check_output(git("rev-list","--objects","--all","--",*paths)).decode().splitlines():
    obj,_,src = row.partition(" ")
    if src and obj != now.get(src):
        requests.append((src,obj))
check = run(git("cat-file","--batch-check"),input="".join(obj+"\n" for _,obj in requests).encode(),
            stdout=PIPE,check=True).stdout.decode().splitlines()
assert len(check)==len(requests)

def save_bytes(name,content):
    name.parent.mkdir(exist_ok=True,parents=True)
    if name.exists():
        assert name.read_bytes()==content
    else:
        name.write_bytes(content)

for (src,obj),info in zip(requests,check):
    if info.split()[1]!="blob":
        continue
    assert src in now
    old = check_output(git("cat-file","blob",obj))
    current = (Path("..")/src).read_bytes()
    assert len(old)==int(info.split()[2])
    category = "changed"
    if current.startswith(old):
        category = "earlier prefix"
    elif src.endswith(".gz") and gzip.decompress(current)==gzip.decompress(old):
        category = "same decompressed"
    elif src.endswith(".py"):
        category = "program"
    elif src.endswith((".png",".pdf")):
        category = "render"
    elif src.endswith(".md"):
        category = "wording"
    elif src.endswith(".log") and current.splitlines()[0:1]+current.splitlines()[2:]==old.splitlines():
        category = "added log command"
    versions.append(dict(source=src,object=obj,sha256=sha256(old).hexdigest(),bytes=len(old),kind=category,
                 current_sha256=sha256(current).hexdigest(),current_bytes=len(current)))
    if src.startswith(snp) and not src.endswith(".py"):
        save_bytes(earlier/src.removeprefix(snp),old)

# The three retained tables provide counts only for 67p2. Preserve the
# textual precision of every retained numerator and denominator. Exclude
# calls, animal assignments, fractions, library groups and all tests.
for version in ("first","k6","s11"):
    table = ("window_calls.tsv.gz" if version=="first" else version+"/window_calls.tsv.gz")
    name = (Path("..")/snp/"results" if version=="first" else earlier/"results") / table
    keys = ["lib","chrom","mb","a","nn","nalt","n"]
    if version!="first":
        keys.append("nq")
    with gzip.open(name,"rt") as f:
        data = list(csv.DictReader(f,delimiter="\t"))
    content = StringIO()
    writer = csv.DictWriter(content,fieldnames=keys,delimiter="\t",lineterminator="\n",extrasaction="ignore")
    writer.writeheader()
    writer.writerows(data)
    save_bytes(inputs/version/"window_calls.tsv.gz",gzip.compress(content.getvalue().encode(),mtime=0))
    print(version,len(data),"rows. Retained fields",keys)
text = StringIO()
writer = csv.DictWriter(text,fieldnames=list(versions[0]),delimiter="\t",lineterminator="\n")
writer.writeheader()
writer.writerows(versions)
save_bytes(out/"history_records.tsv",text.getvalue().encode())
print("Earlier records",len(versions),"at",len(set(v["source"] for v in versions)),"paths")
