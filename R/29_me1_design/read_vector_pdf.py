"""Decode PDF text and primitive paths into scalar fields for R.
Coordinates remain in the native page frame. No panel, color, signal,
sample or locus selections are made by the decoder.
"""
import pandas as pd
import pymupdf


def decode(path):
    with pymupdf.open(filename=path,filetype="pdf") as pdf:
        assert len(pdf)==1
        page=pdf[0]
        print("PyMuPDF",pymupdf.__version__,page.rect,flush=True)
        labels=pd.DataFrame(page.get_text("words"),
            columns=["x0","y0","x1","y1","word","block","line","token"])
        shapes=[]
        parts=[]
        for i,shape in enumerate(page.get_drawings()):
            color=shape.get("color") or (None,None,None)
            fill=shape.get("fill") or (None,None,None)
            shapes.append((i,shape["seqno"],shape["type"],*color,*fill,*shape["rect"]))
            for j,part in enumerate(shape["items"]):
                points=(*part[1],*part[2]) if part[0]=="l" else (None,)*4
                parts.append((i,j,part[0],*points))
    geometry=pd.DataFrame(shapes,columns=["j","sequence","kind","edge_r","edge_g","edge_b",
                          "fill_r","fill_g","fill_b","x0","y0","x1","y1"])
    paths=pd.DataFrame(parts,columns=["j","part","type","x0","y0","x1","y1"])
    return dict(labels=labels,geometry=geometry,parts=paths)

