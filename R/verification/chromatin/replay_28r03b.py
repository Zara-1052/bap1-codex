"""Check the extra quiet and autosome-only quantiles from the raw BigWigs.
Run from research/R with the astra interpreter. Create two temporary copies
of the archived program, adding the missing populations and redirecting
every output. The numbered R sections never read these reference products.
"""
from pathlib import Path
import subprocess
import os
import tempfile
import sys
from hashlib import sha256
root = Path("../reviews/opus_redteam/code")
target = Path("verification/chromatin/fields/28r03b").resolve()
target.mkdir(parents=True, exist_ok=True)
source_target = 'OUT = Path("/data2/codex/research/reviews/opus_redteam/results")'
versions = {
    "claim1_quantiles.py": ("dca3487627981eaa6adaf1cc0c8d505093fea037dfa0a2ea5fca04c066dce6fb",
        '"outside_up": ~up_r,',
        '"outside_up": ~up_r, "quiet_outside_up": ((lab_r == 0) | (lab_r == 1)) & ~up_r,'),
    "claim1_gate.py": ("3d2ceea62250efd871d7fd2a799aedb89b2dcadda452c45058b6804c3bce5665",
        '"lab_set_p99": labset,',
        '"lab_set_p99": labset, "lab_without_X": labset & (lab >= 0),')
}
tmp = tempfile.mkdtemp(prefix="replay_quiet_",dir=os.environ["TMPDIR"])
if __name__=="__main__":
    for name, (digest,before,after) in versions.items():
        original = (root / name).read_bytes()
        assert sha256(original).hexdigest()==digest
        code = original.decode()
        assert code.count(source_target)==1 and code.count(before)==1
        code = code.replace(source_target, f"OUT = Path({str(target)!r})").replace(before,after)
        assert source_target not in code
        path = Path(tmp) / name
        path.write_text(code)
        print(name,digest,after,flush=True)
        subprocess.run([sys.executable,"-I",str(path)],cwd=tmp,check=True)

