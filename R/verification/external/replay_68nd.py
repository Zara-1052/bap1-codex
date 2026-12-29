"""python -B verification/external/replay_68nd.py
Isolate the quality summary from collection. The omitted chromosome table
comes from the historic calculation. This verifies the earlier reporting only.
"""
from nano_replay import isolated, output, sys
import subprocess
import shutil

dest=output/"quality"
dest.mkdir(parents=True,exist_ok=True)
for version in ("quality","quality_first_report"):
    root,env=isolated(("summarize",version),("quality_omissions.tsv.gz",),(version,))
    result=subprocess.run([sys.executable,"-B",version+".py","summary"],env=env,cwd=root,capture_output=True,text=True)
    print(version,result.returncode,result.stderr[-750:],result.stdout[:400])
    if version=="quality":
        assert result.returncode==1 and "unsupported operand type(s) for -: 'str' and 'str'" in result.stderr
        assert not (root/"results/quality.tsv").exists()
    else:
        assert result.returncode==0
        shutil.copyfile(root/"results/quality.tsv",dest/"quality_first_report.tsv")
