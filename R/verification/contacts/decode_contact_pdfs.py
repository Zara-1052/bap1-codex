"""Decode PDF vector paths as geometry only. Run from research/R under astra.
Read the short brief from both saved revisions without any Git change.
"""
from pathlib import Path
import csv,hashlib,subprocess
import pymupdf as pdf

output=Path("verification/contacts")
titles=["gene_chemistry","gene_scale","scale_contrast","contact_choice"]
files={name:Path("../synthesis/figures",name+".pdf").read_bytes() for name in titles}
files["brief"]=Path("../Synthesis.pdf").read_bytes()
files["first"]=subprocess.check_output(["git","-C","..","show","f5301af0:Synthesis.pdf"])
def pigment(c):
    return "-" if c is None else "".join(f"{round(255*x):02x}" for x in c)
print(pdf.version)
with (output/"39o_vectors.tsv").open("w",newline="") as handle:
    store=csv.writer(handle,delimiter="\t")
    store.writerow(["file","page","page_width","page_height","path","type","items","fill","line","left","top","right","bottom"])
    for key,data in files.items():
        print(key,hashlib.sha256(data).hexdigest())
        doc=pdf.open(stream=data,filetype="pdf")
        for j in ([0,2] if key in ("brief","first") else [0]):
            p=doc[j]
            paths=p.get_drawings()
            for i,a in enumerate(paths):
                store.writerow([key,j+1,p.rect.width,p.rect.height,i,a["type"],len(a["items"]),pigment(a["fill"]),
                                pigment(a["color"]),*a["rect"]])
            print("  page",j+1,len(paths),"paths")
            if key=="first":
                (output/f"39o_previous_page{j+1}.txt").write_text(p.get_text())
