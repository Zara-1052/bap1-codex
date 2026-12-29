"""From research/R after verification/rna/run_67_connected.sh.
Compare all scientific products, using decompressed data for compressed
formats and rendered pages for PDF graphics. Report discrepancies explicitly.
"""
import csv,gzip,hashlib,os,subprocess
from pathlib import Path

chapter=Path("67_snp_blocks")
evidence=Path("verification/rna")
name=os.environ.get("SNP_REPLAY_NAME","67_connected")
rerun=evidence/"iterations"/name
def all_files(root):
    paths={p.relative_to(root) for p in root.rglob("*") if p.is_file()}
    return {p for p in paths if p.suffix not in (".R",".cpp",".md",".sha256")}
def hash_bytes(data):
    return hashlib.sha256(data).hexdigest()
def normalized(path):
    if path.suffix==".pdf":
        proc=subprocess.run(["pdftoppm","-scale-to","2000",str(path)],stdout=subprocess.PIPE,check=True)
        assert proc.stdout.startswith(b'P6')
        return "render",hash_bytes(proc.stdout)
    if path.suffix in (".gz",".rds"):
        with gzip.open(path,"rb") as h:
            return "uncompressed",hashlib.file_digest(h,"sha256").hexdigest()
    return "exact",hash_bytes(path.read_bytes())
paths=all_files(chapter)
actual=all_files(rerun)
rows=[]
for rel in sorted(paths|actual):
    if rel not in paths or rel not in actual:
        rows.append([rel,"absent",int(rel in paths),int(rel in actual),False])
        continue
    kind,a=normalized(chapter/rel)
    _,b=normalized(rerun/rel)
    rows.append([rel,kind,a,b,a==b])
dest=evidence/f"{name}.tsv"
with dest.open("w") as f:
    out=csv.writer(f,delimiter="\t",lineterminator="\n")
    out.writerow(["relative","method","first_sha256","fresh_sha256","pass"])
    out.writerows(rows)
fail=[r for r in rows if not r[-1]]
print(len(rows),"products,",len(fail),"differences")
for r in fail[:30]:print(*r)
# The supplied nn depth column was stored as numeric and read back as
# integer on the connected branch. Test all text fields exactly after
# decoding TSV quotation only. Do not reinterpret the decimal strings.
def unquote(path):
    reader=gzip.open if path.suffix==".gz" else open
    with reader(path,"rt") as f:
        return list(csv.reader(f,delimiter="\t"))
decoded=[]
for rel,kind,*rest in fail:
    if kind=="absent" or not rel.name.endswith((".tsv",".tsv.gz")):
        raise ValueError("Unmatched product "+str(rel))
    a=unquote(chapter/rel)
    b=unquote(rerun/rel)
    if a!=b:raise ValueError("Unequal field in "+str(rel))
    decoded.append([str(rel),len(a)-1,len(a[0]),sum(len(t) for t in a[1:]),True])
with (evidence/f"{name}_fields.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["relative","rows","columns","entries","all_text_identical"])
    w.writerows(decoded)
print("All differing files decode to identical TSV strings",decoded)
assert all(not p.is_symlink() for p in rerun.rglob("*"))
print("All saved tables and rendered pages agree.")
