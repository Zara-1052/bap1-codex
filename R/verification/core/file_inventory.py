"""From research/R. Record local files only. No transfers or Git operations.

python3 -B verification/core/file_inventory.py
    Compare all listed files to verification/contents.sha256, with no writes.
    Unexpected extra files are listed separately. An empty directory is not
    a data file. This works with the Python standard library on a laptop.

For a new recorded version, use the functions below as shown in
documentation/execution.md. Only the manifest itself is omitted.
"""
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib, os, csv, unicodedata, sys
manifest=Path("verification/contents.sha256")
def paths():
    assert Path("documentation/assignment/GOAL.md").is_file()
    result=[]
    names=defaultdict(list)
    for base,dirs,files in os.walk(".",followlinks=False):
        for entry in files+dirs:
            p=Path(base)/entry
            if p.is_symlink(): raise RuntimeError(("Link outside the plain file list",str(p)))
            names[unicodedata.normalize("NFD",str(p)).casefold()].append(str(p))
        for f in files:
            p=Path(base)/f
            if p==manifest: continue
            if not p.is_file() or any(x in str(p) for x in ("\t","\n","\r","\\",":")):
                raise ValueError(("Check this filename before recording",str(p)))
            result.append(str(p))
    conflicts=[v for v in names.values() if len(v)>1]
    if conflicts: raise ValueError(("Possible case or normalization collisions",conflicts[:4]))
    return sorted(result)
def stamp(path):
    x=os.stat(path)
    return (x.st_dev,x.st_ino,x.st_size,x.st_mtime_ns,x.st_ctime_ns)
def measure(name):
    before=stamp(name)
    h=hashlib.sha256()
    with open(name,"rb") as f:
        while True:
            b=f.read(4*1024*1024)
            if not b:break
            h.update(b)
    if before!=stamp(name): raise RuntimeError("File changed during read "+name)
    return (name,h.hexdigest(),*before)
def chunks(files):
    # Fixed-size batches avoid a future object per file on large trees.
    total=0
    with ThreadPoolExecutor(max_workers=2) as executor:
        for i in range(0,len(files),512):
            for row in executor.map(measure,files[i:i+512]):
                total+=row[4]
                yield row
            if i%5120==0:print("Through",i+len(files[i:i+512]),"files",total,"bytes",flush=True)
def preliminary(scratch):
    # A live log or developing guide should only enter the final pass.
    # Hash the large measurement files now. A changed inode, timestamp
    # or size will force another read when the final list is written.
    files=[x for x in paths() if os.stat(x).st_size>=262144 and
           not x.endswith((".log",".md",".html")) and
           not x.startswith(("verification/core/","verification/coverage.","verification/limits.",
                             "verification/differences.","verification/historical.","verification/tools."))]
    print("Preliminary",len(files),sum(os.stat(x).st_size for x in files),"bytes",flush=True)
    with open(scratch,"x") as output:
        w=csv.writer(output,delimiter="\t",lineterminator="\n")
        for row in chunks(files):
            w.writerow(row)
    print("Completed large-file read")
def record(scratch=None):
    files=paths()
    stamps={p:stamp(p) for p in files}
    found={}
    if scratch:
        with open(scratch) as f:
            for name,sha,*prior in csv.reader(f,delimiter="\t"):
                if stamps.get(name)==tuple(map(int,prior)):found[name]=sha
    print("Unchanged large files after first read",len(found))
    for name,sha,*before in chunks([p for p in files if p not in found]):
        found[name]=sha
    assert files==paths() and set(found)==set(files)
    assert all(stamps[p]==stamp(p) for p in files)
    with manifest.open("x",encoding="utf-8") as f:
        for name in files:f.write(found[name]+"  "+name+"\n")
    assert manifest.read_text().splitlines()==[found[p]+"  "+p for p in files]
    print(len(files),"listed files,",sum(v[2] for v in stamps.values()),"listed bytes")
    print("Manifest",measure(str(manifest))[:2],manifest.stat().st_size,"bytes")
def verify():
    expected={}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        sha,name=line.split("  ",1)
        if len(sha)!=64 or name in expected or Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError("Invalid manifest entry "+name)
        expected[name]=sha
    observed=set(paths())
    absent=sorted(set(expected)-observed)
    extra=sorted(observed-set(expected))
    changed=[]
    for name,sha,*before in chunks(sorted(observed.intersection(expected))):
        if sha!=expected[name]:
            changed.append(name)
            print("Changed",name)
    print(len(expected),"listed,",len(changed),"changed,",len(absent),"absent,",len(extra),"extra")
    for name in absent:print("Missing",name)
    for name in extra:print("Extra",name)
    if changed or absent:sys.exit(1)
if __name__=="__main__":verify()
