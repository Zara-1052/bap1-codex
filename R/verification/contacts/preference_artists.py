# Extract plotted data from both inspected source layouts without
# executing any of their file writes. Use a private rendering cache.
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

review = Path("../reviews/synthesis_contacts")
def inspect(path):
    script = path.read_text()
    script = script[:script.index("fig.canvas.draw()")].replace("from anchors import OUT","")
    assert not any(cmd in script for cmd in ["savefig(", "to_csv(", "open(", "write(", "subprocess", "mkdir("])
    env = dict(OUT=review)
    exec(script,env)
    fig = env["fig"]
    points,means,intervals = [],[],[]
    for age,ax in zip(["P13","adult"],fig.axes[:2]):
        for index,points_group in enumerate(ax.collections):
            band=index//2
            for replicate,(x,y) in enumerate(points_group.get_offsets()):
                points.append([age,band,index%2,replicate,x,y])
        for index,line in enumerate(ax.lines[1:]):
            for condition,(x,y) in enumerate(zip(line.get_xdata(),line.get_ydata())):
                means.append([age,index,condition,x,y])
    for group,ax in zip(["B","C"],fig.axes[2:]):
        for index,(line,point,text) in enumerate(zip(ax.lines[4:],ax.collections,ax.texts)):
            left,right = line.get_xdata()
            x,y = point.get_offsets()[0]
            assert np.allclose(line.get_ydata(),y)
            intervals.append([group,index,x,y,left,right,text.get_text()])
    assert len(intervals)==16 and len(points)==48 and len(means)==16
    plt.close(fig)
    return dict(points=pd.DataFrame(points,columns=["age","band_id","condition","replicate","x","y"]),
                means=pd.DataFrame(means,columns=["age","band_id","condition","x","y"]),
                effects=pd.DataFrame(intervals,columns=["panel","number","x","y","low","high","label"]))

initial = inspect(review/"checks/first_figure.source.py.txt")
final = inspect(review/"code/figure.py")
for name in initial:
    pd.testing.assert_frame_equal(initial[name],final[name],check_exact=True)
