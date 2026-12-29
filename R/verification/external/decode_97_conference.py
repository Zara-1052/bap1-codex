"""Extract embedded panels in the archived 12-page PDF, including covered panels.
Run with astra Python -B from research/R. The scientific calculations are in R.
"""
from pathlib import Path
import os, csv, hashlib
import pymupdf as pdf
deck = Path("../discussion/URS-methylation.pdf")
dest = Path("verification/external/iterations/97") / os.getenv("BAP1_URS","conference1")
dest.mkdir(parents=True,exist_ok=False)
with pdf.open(deck) as doc, (dest/"panels.tsv").open("x") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["page","reference","width","height","colour","x0","y0","x1","y1","sha256","file"])
    print(deck, hashlib.sha256(deck.read_bytes()).hexdigest(),doc.page_count)
    assert doc.page_count==12
    for i, page in enumerate(doc,1):
        if i not in range(7,11):continue
        for item in page.get_images():
            idx=item[0]
            x=doc.extract_image(idx)
            raw=x["image"]
            filename=f"p{i}_{idx}."+x["ext"]
            (dest/filename).write_bytes(raw)
            rect=page.get_image_rects(idx)
            assert len(rect)==1
            w.writerow([i,idx,x["width"],x["height"],x["colorspace"],*rect[0],hashlib.sha256(raw).hexdigest(),filename])
            print(filename,x["width"],x["height"],"panel",tuple(rect[0]))
            # Temporary local preview of this embedded object.
            im=pdf.Pixmap(raw)
            while im.width>960 or im.height>960:
                im.shrink(1)
            im.save(str(Path(os.environ["TMPDIR"])/f"conference_{idx}.png"))
