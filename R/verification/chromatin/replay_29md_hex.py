"""Compare native matplotlib hexbin membership counts with 29md15.
Use astra Python and an existing private TMPDIR for matplotlib.
"""
from pathlib import Path
import os
os.environ["MPLCONFIGDIR"]=os.environ["TMPDIR"]
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import pandas as pd
table=pd.read_csv("../investigations/polycomb/results/me1_figure_collections.tsv.gz",sep="\t")
figure,axes=plt.subplots()
layer=axes.hexbin(table.logFC_P63,table.logFC_P78,gridsize=70,mincnt=1,norm=LogNorm(vmin=1))
observed=pd.DataFrame(layer.get_offsets(),columns=["x","y"])
observed["count"]=layer.get_array().astype(int)
print(matplotlib.__version__,len(observed),observed["count"].sum(),observed["count"].max())
observed.to_csv(Path("verification/chromatin/29md15_hexbin.tsv"),sep="\t",index=False)
plt.close(figure)
