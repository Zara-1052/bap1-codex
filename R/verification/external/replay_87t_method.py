# Reproduce the estimate.py first failed lookup at its original
# statement. Later changes to the program are outside this check.
from pathlib import Path
import sys,hashlib
import pandas as pd
root=Path("../reviews/opus_audit/astra_timing").resolve()
source=root/"code/estimate.py"
print(source,hashlib.sha256(source.read_bytes()).hexdigest())
sys.path.insert(0,str(source.parent))
src=source.read_text()
trace=(root/"logs/estimate_attempt1_failed.log").read_text()
statement="mut = libs.gt.eq('mut').to_numpy()[m]"
assert statement in trace
statement2=statement.replace("libs.gt","libs['gt']")
assert statement2 in src
namespace=dict(__file__=str(source),__name__="failed_estimate")
exec(compile(src.replace(statement2,statement),str(source),"exec"),namespace)
d=root/"results/counts"
libs=pd.read_csv(d/"libraries.tsv",sep="\t")
frank=pd.read_csv(d/"counts_unique.tsv.gz",sep="\t")
a,b,*_=namespace["frank_groups"](frank)
values=namespace["stat_groups"](frank[libs['sample']].to_numpy(float),libs.total_unique.to_numpy(),a,b,'RoM')
try:
    namespace["effects"](values,libs)
    raise RuntimeError('expected failed genotype lookup')
except AttributeError as error:
    print(repr(error))
    assert str(error) in trace
