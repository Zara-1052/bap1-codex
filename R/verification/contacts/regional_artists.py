"""Isolated read-only extraction for 34y. No figure or table writer is invoked."""
from pathlib import Path
import hashlib
import os
import tempfile
os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="contact-mpl-", dir=os.environ["TMPDIR"])
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path("../investigations/contacts")
code = root / "code"

def contents(source):
    value = source.read_bytes()
    print(source, hashlib.sha256(value).hexdigest(), flush=True)
    return value.decode()

style = contents(code / "plot_style.py")
# Remove the renderer/export function; keep only the color, text and
# read-only layout and decimal-input transformations.
style = style[:style.index("def save(")] + style[style.index("def tab("):]
style = style.replace("from common import *", "")

def extract(path, group):
    display = {}
    env = dict(np=np, pd=pd, OUT=root / "results")
    env["save"] = lambda fig, name: display.update(figure=fig)
    env["tsv"] = lambda data, name: display.update(pairs=data)
    text = contents(code / path).replace("from plot_style import *", "")
    block = style + "\n" + text
    forbidden = ["savefig(", "open(", "to_csv(", "to_parquet(", "write(", "unlink(", "subprocess"]
    assert not any(term in block for term in forbidden)
    exec(block, env)
    fig = display["figure"]
    fig.canvas.draw()
    tables = {}
    if "pairs" in display:
        tables["pairs"] = display["pairs"].reset_index(drop=True)
    axes = [ax for ax in fig.axes if getattr(ax,'_colorbar',None) is None]
    assert len(axes) == (4 if group == "rna" else 5), len(axes)
    heat = []
    for tag, ax in zip("ABCDE", axes):
        if ax.images:
            image = ax.images[0]
            matrix = np.asarray(image.get_array())
            low, high = image.get_clim()
            assert image.origin == "lower" and matrix.shape == (5,5)
            labels = [artist for artist in ax.texts if artist.get_transform() == ax.transData]
            assert len(labels) == 50
            for index,(r,c) in enumerate(np.ndindex(matrix.shape)):
                value, number = labels[index*2:index*2+2]
                heat.append((tag,r+1,c+1,float(matrix[r,c]),low,high,value.get_text(),
                             int(number.get_text().replace(",","")),value.get_color()=="white"))
            continue
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        if group == "rna" and tag == "B":
            pairs = [(*item.get_offsets()[0],mpl.colors.to_hex(item.get_facecolors()[0])) for item in ax.collections]
            tables["dots"] = pd.DataFrame(pairs,columns=["x","y","colour"])
            tables["means"] = pd.DataFrame([(line.get_xdata()[0],np.mean(line.get_ydata()),text.get_text())
                                         for line,text in zip(ax.lines[1:],ax.texts)],columns=["x","y","label"])
        elif group == "context" and tag == "D":
            data = []
            means = []
            for outcome,item,line in zip(["mc","hmc","total"],ax.collections,ax.lines[1:]):
                data.extend((outcome,float(x),float(y)) for x,y in item.get_offsets())
                means.extend((outcome,float(x),float(y)) for x,y in zip(line.get_xdata(),line.get_ydata()))
            tables["dots"] = pd.DataFrame(data,columns=["outcome","x","change"])
            tables["means"] = pd.DataFrame(means,columns=["outcome","x","change"])
        else:
            points = [item.get_offsets()[0] for item in ax.collections]
            ranges = [line for line in ax.lines if line.get_transform() == ax.transData]
            text = [t.get_text() for t in ax.texts if t.get_transform() == ax.transData]
            assert len(points)==len(ranges)==len(text)
            data = []
            for (x,y),line,lab in zip(points,ranges,text):
                low,high = line.get_xdata()
                assert np.all(line.get_ydata()==y)
                assert xlim[0] <= low <= high <= xlim[1] and ylim[0] <= y <= ylim[1]
                data.append((x,y,low,high,lab))
            tables[tag] = pd.DataFrame(data,columns=["x","y","low","high","label"])
    if heat:
        tables["cells"] = pd.DataFrame(heat,columns=["panel","row","column","value","low","high","label","bins","white"])
    plt.close(fig)
    return tables

stems = dict(cg="axes",rna="rna",context="context")
versions = []
source = {}
for key, stem in stems.items():
    current = extract(f"plot_{stem}.py",key)
    source[key] = current
    for tag in (["initial","spacing"] if key=="cg" else ["initial"]):
        path = f"history/plot_{stem}-{tag}.py"
        previous = extract(path,key)
        for table, frame in current.items():
            pd.testing.assert_frame_equal(frame,previous[table],check_exact=True)
            versions.append((path,table,len(frame)))
history = pd.DataFrame(versions,columns=["source","table","rows"])
