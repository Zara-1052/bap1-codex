"""Read original page text and render a fresh copy with the supplied renderer.
Start at research/R. Use astra Python -B. This is a presentation test only.
"""
from pathlib import Path
import csv,hashlib,shutil,subprocess,sys,os
import pymupdf as pdf
from matplotlib.font_manager import FontProperties, findfont
ref=Path("..").resolve()
dir=Path("verification/external/iterations/95")/os.getenv("BAP1_REVIEW_PRINT","print1")
dest=dir/"verification"
dest.mkdir(parents=True,exist_ok=False)
program=ref/"verification"/"brief.py"
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
for name in ["same_sites.pdf","brief.py"]:
    shutil.copyfile(program.parent/name,dest/name)
report=ref/"Review.pdf"
source=(ref/"logs"/"brief_final.log").read_text().splitlines()
assert sha(program) == source[3].split()[0] and sha(report)==source[-2].split()[-1]
print("Final script",sha(program),"Review.pdf",sha(report))
subprocess.run([sys.executable,"-B",str(dest/"brief.py")],check=True)
with pdf.open(report) as archived, pdf.open(dir/"Review.pdf") as fresh:
    assert len(archived)==len(fresh)==2
    for i, (original, current) in enumerate(zip(archived,fresh),1):
        # The PDF container can carry a new document ID. Compare text
        # geometry, full page raster and words in content order.
        words=original.get_text("words")
        assert words==current.get_text("words")
        assert all(0<w[0]<w[2]<original.rect.width and 0<w[1]<w[3]<original.rect.height for w in words)
        assert original.get_text()==current.get_text()
        pix=original.get_pixmap(dpi=144).samples
        assert pix==current.get_pixmap(dpi=144).samples
        (dir/f"page{i}.txt").write_text(original.get_text())
        with (dir/f"words{i}.tsv").open("x") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(["x0","y0","x1","y1","word","block","line","index"])
            writer.writerows(words)
        print(i,len(words),"words, complete raster at 144 dpi",hashlib.sha256(pix).hexdigest())
# These earlier programs were not retained. Only test the logged failing
# operation, with the available final font. Do not assert byte recovery.
for tag in ("test","font","render"):
    log=(ref/"logs"/f"brief_{tag}.log").read_text().splitlines()
    print(tag,log[3].split()[0],log[-2])
font=findfont(FontProperties(family="DejaVu Sans",weight="bold"),fallback_to_default=False)
doc=pdf.open()
page=doc.new_page(width=612,height=792)
try:
    page.insert_text((38,35),"FERGUSON LAB     /     BAP1 AND NEURONAL DEVELOPMENT",
                     fontname="Bold",fontfile=Path(font),fontsize=8.4)
except ValueError as exc:
    assert str(exc)=="bad fontfile"
    print("Diagnostic with a path object",exc)
else:
    print("Path object accepted by this decoder")
page.insert_text((38,35),"FERGUSON LAB     /     BAP1 AND NEURONAL DEVELOPMENT",
                 fontname="Bold",fontfile=str(font),fontsize=8.4)
text="19 DEC 2026      ·      1 / 2"
width=pdf.Font(fontfile=str(font)).text_length(text,fontsize=8.3)
assert 436+width <= 574 and 461+width > 574
print("Right edges in points at the early and final placements",461+width,436+width)
doc.close()
