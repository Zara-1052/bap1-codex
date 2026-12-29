# Original scratch window file was absent. Regenerate it and save
# every unrounded coefficient under this fresh verification location.
from pathlib import Path
import sys, hashlib
audit=Path("../reviews/opus_audit/astra_timing").resolve()
path=audit/"code/background.py"
out=Path("verification/external/iterations/87t/background")
out.mkdir(parents=True,exist_ok=False)
sys.path.insert(0,str(path.parent))
print(path,hashlib.sha256(path.read_bytes()).hexdigest())
body=path.read_text().replace("%.6g","%.17g")
scope=dict(__name__="background",__file__=str(path))
exec(compile(body,str(path),"exec"),scope)
scope["main"](audit/"results/counts",out)
