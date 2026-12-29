"""Replay all distribution checks on a fresh private output tree.
Run with the original astra environment from research/R and a private
TMPDIR. Preserve the tree instead of removing it after validation.
"""
from pathlib import Path
from tempfile import mkdtemp
import hashlib, os
source = Path("../synthesis/code/replay_scale.py").resolve()
print(source,hashlib.sha256(source.read_bytes()).hexdigest(),flush=True)
env={"__file__":str(source), "__name__":"read_only_reproduction"}
exec(compile(source.read_text(),str(source),"exec"),env)
temp = Path(mkdtemp(prefix="scale_38u_",dir=os.environ["TMPDIR"]))
print("Private outputs",temp,flush=True)
env["verify"](temp,True)
