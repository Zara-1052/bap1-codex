"""Collect plot_contacts draws from both inspected programs without archive writes."""
import os
import tempfile
from pathlib import Path
os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="partner-mpl-",dir=os.environ["TMPDIR"])
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import hashlib
import pandas as pd
import numpy as np

root = Path("../investigations/contacts")
def read(name):
    p = root / "code" / name
    text = p.read_bytes()
    print(p,hashlib.sha256(text).hexdigest())
    return text.decode()

style = read("plot_style.py")
style = style[:style.index("def save(")] + style[style.index("def tab("):]
style = style.replace("from common import *","")
def inspect(name):
    text = read(name).replace("from plot_style import *","")
    block = style + "\n" + text
    assert not any(k in block for k in ["savefig(","open(","tsv(","to_csv(","to_parquet(","write(","subprocess"])
    panel = {}
    env = dict(OUT=root/"results",pd=pd,np=np,save=lambda fig,stem:panel.update(figure=fig))
    exec(block,env)
    fig = panel["figure"]
    fig.canvas.draw()
    values = []
    for label,ax in zip("ABC",fig.axes):
        for line,point,txt in zip(ax.lines,ax.collections,ax.texts):
            x,y = point.get_offsets()[0]
            lo,hi = line.get_xdata()
            assert all(v==y for v in line.get_ydata()) and txt.get_position()[1]==y
            values.append((label,x,y,lo,hi,txt.get_text()))
    ax = fig.axes[3]
    libraries = []
    means = []
    for i,(point,line) in enumerate(zip(ax.collections,ax.lines)):
        group = "ctrl" if i<5 else "mut"
        quintile = 1+i%5
        for j,(x,y) in enumerate(point.get_offsets()):
            libraries.append((f"{group}_M{j+1}",quintile,float(x),float(y)))
        means.append((group,quintile,np.mean(line.get_xdata()),line.get_ydata()[0]))
    plt.close(fig)
    return dict(ranges=pd.DataFrame(values,columns=["panel","x","y","low","high","label"]),
                points=pd.DataFrame(libraries,columns=["sample","quintile","x","log_ratio"]),
                means=pd.DataFrame(means,columns=["group","quintile","center","mean"]))

current = inspect("plot_contacts.py")
old = inspect("history/plot_contacts-initial.py")
for name in ["points","means"]:
    pd.testing.assert_frame_equal(current[name],old[name],check_exact=True)
pd.testing.assert_frame_equal(current["ranges"].drop(columns="y"),old["ranges"].drop(columns="y"),check_exact=True)
