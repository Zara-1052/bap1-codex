# Re-run discussion calculations without a supplied meeting table.
# From research/R. Use private TMPDIR and put mariner Rscript on PATH.
import csv
import gzip
import hashlib
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

project=Path.cwd()
chapter=Path("97_contact_discussion")
root=Path(tempfile.mkdtemp(dir=os.environ["TMPDIR"],prefix="verify_97d_"))
evidence=Path("verification/contacts") / os.environ.get("BAP1_CONTACT_SLIDES","97d_connected.tsv")
print("Isolated root",root)
for folder in ("shared","30_loops","31_panels","34_regional","38_gene_contacts","39_contact_reviews",
               "39_trans","80_discordance"):
    (root/folder).symlink_to(project/folder,target_is_directory=True)
(root/chapter).mkdir()
for script in sorted(chapter.glob("section_97d*.R")):
    print("Rscript",script,hashlib.sha256(script.read_bytes()).hexdigest())
    shutil.copyfile(script,root/script)
    subprocess.run(["Rscript",str(script)],cwd=root,check=True)

def digest(file):
    payload=file.read_bytes()
    if file.suffix==".gz":
        payload=gzip.decompress(payload)
    return hashlib.sha256(payload).hexdigest()

expected=sorted((chapter/"tables").glob("*"))
observed=sorted(x.relative_to(root) for x in (root/chapter/"tables").glob("*"))
assert expected==observed
rows=[]
for file in expected:
    first=digest(file)
    replay=digest(root/file)
    rows.append([file, first, replay, first==replay])
with evidence.open("x") as handle:
    writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
    writer.writerow(["table","first","connected","equal"])
    writer.writerows(rows)
assert all(x[-1] for x in rows)
print(len(rows),"matching tables")
