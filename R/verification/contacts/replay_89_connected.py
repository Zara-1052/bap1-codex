# From research/R. Use astra Python -B, mariner Rscript on PATH and
# TMPDIR on private scratch. This is a separate connected verification.
import csv
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import fitz
from PIL import Image

project = Path.cwd()
chapter = Path("89_kinetics")
temporary = Path(tempfile.mkdtemp(dir=os.environ["TMPDIR"],prefix="independent_89_"))
evidence = Path("verification/contacts") / os.environ.get("BAP1_KINETIC_CHAIN","89_connected.tsv")
print("Connected root",temporary)
# Inputs link from this temporary tree to the independently regenerated
# chapters. No chapter output or reference table is present at startup.
for folder in ("shared","01_measurements","20_fragments","45_acquisition","47_progression"):
    (temporary/folder).symlink_to(project/folder,target_is_directory=True)
for script in chapter.rglob("*.R"):
    target=temporary / script
    target.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(script,target)
assert not (temporary / chapter / "tables").exists()
steps=sorted(chapter.glob("section_*.R"))+sorted((chapter/"historical").glob("section_*.R"))
for script in steps:
    print("Rscript",script)
    print(hashlib.sha256(script.read_bytes()).hexdigest(),script)
    subprocess.run(["Rscript",str(script)],cwd=temporary,check=True)

def summarize(path):
    payload=path.read_bytes()
    units="file"
    if path.suffix==".gz":
        payload=gzip.decompress(payload)
        units="uncompressed"
    elif path.suffix==".pdf":
        with fitz.open(path) as pdf:
            assert len(pdf)==1
            payload=pdf[0].get_pixmap(dpi=190).samples
        units="190 dpi"
    elif path.suffix==".png":
        with Image.open(path) as image:
            payload=image.tobytes()
        units="pixels"
    return (units,hashlib.sha256(payload).hexdigest())

products=sorted(x.relative_to(temporary) for x in (temporary / chapter).rglob("*")
                if x.is_file() and x.suffix!=".R")
expected=sorted(x for x in chapter.rglob("*") if x.is_file() and x.suffix in (".rds",".tsv",".gz",".pdf",".png"))
assert expected==products
rows=[]
for file in products:
    units,digest=summarize(file)
    _,actual=summarize(temporary / file)
    rows.append((file,units,digest,actual,digest==actual))
with evidence.open("x") as handle:
    writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
    writer.writerow(["file","unit","first","connected","equal"])
    writer.writerows(rows)
for record in rows:
    if not record[-1]:
        print("Different",record)
assert all(row[-1] for row in rows)
print(len(steps),"ordered sections",len(rows),"verified products")
