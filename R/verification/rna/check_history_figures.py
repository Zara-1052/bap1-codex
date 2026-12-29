# From research/R   /data2/codex/work/environments/astra/bin/python -B verification/rna/check_history_figures.py
# Inspect the historical renderings without importing any plotting code.
from pathlib import Path
from subprocess import check_output
from io import BytesIO
from hashlib import sha256
import csv
import fitz
from PIL import Image
import numpy as np

git = ["git","--no-pager","--no-optional-locks","-C",".."]
out = Path("verification/rna")
archive = out / "iterations/history"
archive.mkdir(exist_ok=True,parents=True)
versions = []
comparisons = []
wording = []
print("PyMuPDF",fitz.VersionBind,"Pillow",Image.__version__)

def editions(target):
    objects = check_output(git+["rev-list","--objects","--all","--",target]).decode().splitlines()
    objects = [row.split(" ",1)[0] for row in objects if row.endswith(" "+target)]
    current = (Path("..")/target).read_bytes()
    data = {}
    for obj in objects:
        content = check_output(git+["cat-file","blob",obj])
        version = "current" if content==current else "earlier"
        assert version not in data
        data[version] = content
        versions.append(dict(source=target,version=version,object=obj,sha256=sha256(content).hexdigest(),bytes=len(content)))
    assert len(objects)==2 and len(data)==2
    return data["earlier"],data["current"]

def pixels(a,b,format,name,top,scale):
    assert a.shape==b.shape
    # In both old and new versions the title or footer is inside
    # the outer 20 PDF points. Keep the rest of each page intact.
    margin = int(np.ceil(20*scale))
    changed = (a!=b).any(axis=2)
    inside = changed[margin:] if top else changed[:-margin]
    y,x = np.nonzero(changed)
    assert not inside.any() and len(x)>0
    comparisons.append(dict(figure=name,format=format,width=changed.shape[1],height=changed.shape[0],
        margin_px=margin,edge="top" if top else "bottom",changed_pixels=len(y),
        left=x.min(),right=x.max(),first_row=y.min(),last_row=y.max(),other_changes=inside.sum()))

for stem in ["bap1_deletion_rna","candidate_genotype_forest","reference_signature_validation"]:
    path = f"investigations/rna/figures/{stem}"
    top = stem=="bap1_deletion_rna"
    pdfs = editions(path+".pdf")
    pngs = editions(path+".png")
    pages = [fitz.open(stream=data,filetype="pdf") for data in pdfs]
    assert all(len(d)==1 for d in pages)
    old,new = [d[0] for d in pages]
    assert old.rect==new.rect
    margin = old.rect.height-20
    def outside(rect):
        return rect.y0>=20 if top else rect.y1<=margin
    paths = [[path for path in page.get_drawings() if outside(path["rect"])] for page in [old,new]]
    assert paths[0]==paths[1]
    words = [p.get_text("blocks",clip=fitz.INFINITE_RECT()) for p in [old,new]]
    assert words[0][:-1]==words[1][:-1]
    for version,blocks,page in zip(["earlier","current"],words,[old,new]):
        x0,y0,x1,y1,label,_,_ = blocks[-1]
        assert (y1<20 if top else y0>margin)
        visible = page.get_text("blocks")[-1][4].rstrip()
        wording.append(dict(figure=stem,version=version,unchanged_paths=len(paths[0]),
              unchanged_text_blocks=len(blocks)-1,page_width=page.rect.width,
              left=x0,top=y0,right=x1,bottom=y1,beyond_page=max(0,x1-page.rect.width),
              text=label.rstrip(),text_with_page_clip=visible))
    pix = [p.get_pixmap() for p in [old,new]]
    a,b = [np.frombuffer(x.samples,dtype=np.uint8).reshape(x.height,x.width,x.n) for x in pix]
    pixels(a,b,"PDF",stem,top,1)
    a,b = [np.asarray(Image.open(BytesIO(z))) for z in pngs]
    pixels(a,b,"PNG",stem,top,220/72)
    # Retain only the three earlier PDF versions for local visual review.
    old_file = archive / f"{stem}.pdf"
    if old_file.exists():
        assert old_file.read_bytes()==pdfs[0]
    else:
        old_file.write_bytes(pdfs[0])
    print(stem,len(paths[0]),"same drawing paths, earlier overrun",wording[-2]["beyond_page"])
for name,rows in (("figure_versions",versions),("figure_pixels",comparisons),("figure_text",wording)):
    with (out/f"history_{name}.tsv").open("x") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
