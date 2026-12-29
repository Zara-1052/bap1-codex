# verification/contacts/decode_89_paths.py
# Decode the original and R PDFs as vectors. From research/R with astra Python.
# The numerical interpretation of their coordinates is in check_89k.R.
import csv
import hashlib
import os
from pathlib import Path

import fitz
from PIL import Image

out=Path("verification/contacts/iterations/89") / os.environ.get("BAP1_PATH_FIGURES","curves")
out.mkdir(parents=True,exist_ok=False)
sources = {"archive":Path("../investigations/kinetics/figures"),"R":Path("89_kinetics/figures")}
copies = [Path("../notebook/Figures/Investigations/Study - Kinetics - Figures - Paths.pdf"),
          Path("../notebookLM/Figures/22 - Alternative paths to 5hmCG endpoints.pdf")]
for path in copies:
    assert path.read_bytes()==(sources["archive"]/"paths.pdf").read_bytes()
    print("identical",path)
for version,folder in sources.items():
    for extension in ("pdf","png"):
        path=folder/f"paths.{extension}"
        print(version,path,hashlib.sha256(path.read_bytes()).hexdigest())
    with Image.open(folder/"paths.png") as img:
        print("render",img.size)
        img.verify()
    doc=fitz.open(folder/"paths.pdf")
    assert len(doc)==1
    page=doc[0]
    with (out/f"{version}_text.tsv").open("x") as handle:
        rows=csv.writer(handle,delimiter="\t")
        rows.writerow(["x0","y0","x1","y1","word"])
        rows.writerows(x[:5] for x in page.get_text("words"))
    with (out/f"{version}_vectors.tsv").open("x") as handle:
        rows=csv.writer(handle,delimiter="\t")
        rows.writerow(["object","index","shape","colour","dashes","width","x0","y0","x1","y1"])
        for i,item in enumerate(page.get_drawings()):
            if not item.get("color"):
                continue
            colour = "".join(f"{round(255*v):02x}" for v in item["color"])
            for j,segment in enumerate(item["items"]):
                if segment[0]=="l":
                    box=(*segment[1],*segment[2])
                else:
                    box=tuple(item["rect"])
                rows.writerow([i,j,segment[0],colour,item["dashes"],item["width"],*box])
