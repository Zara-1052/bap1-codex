"""Read the available manuscript vector graphics for 30i2 and 33c4.
Use Python in astra from research/R. Return rectangles, lines and text.
"""
import csv
import hashlib
import os
from pathlib import Path
import pymupdf as pdf

lab=Path(os.environ.get("LAB_RS","/data2/rs_256"))/"hic/cool/paper"
adult=lab/"Figure2_active_cis_loops/figures"
stem="F4G_k27me3_pc1_by_cko_direction.pdf"
files={
    "2C":adult/"F2C_anchor_type_composition.pdf",
    "2F":adult/"F2F_loop_fate_by_class.pdf",
    "4G_initial":Path("../investigations/contacts/source/panel_G_original.pdf"),
    "4G_revised":Path("../reviews/audit_contacts/live")/stem,
    "4G_current":lab/"Figure4_development/figures"/stem
}
def colour(x):
    return "" if x is None else "#"+"".join(f"{round(255*q):02x}" for q in x)
print(pdf.version)
out=Path("verification/contacts")
with (out/"30i233c4_paths.tsv").open("w",newline="") as handle:
    paths=csv.writer(handle,delimiter="\t")
    paths.writerow(["panel","path","part","kind","paint","stroke","x1","y1","x2","y2"])
    for name,file in files.items():
        print(name,file,hashlib.sha256(file.read_bytes()).hexdigest())
        page=pdf.open(file)[0]
        (out/f"30i233c4_{name}.txt").write_text(page.get_text())
        for index,drawing in enumerate(page.get_drawings()):
            for number,item in enumerate(drawing["items"]):
                assert item[0] in ("re","l")
                vertices=list(item[1]) if item[0]=="re" else list(item[1])+list(item[2])
                paths.writerow([name,index,number,item[0],colour(drawing["fill"]),colour(drawing["color"]),*vertices])
