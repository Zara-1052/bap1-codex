"""Run only the check-only entry point. Never call the read-staging or build branch."""
from pathlib import Path
import sys,os,hashlib
import numpy as np
import pandas as pd
root=Path("..").resolve()
work=Path(os.getenv("BAP1_WORK","/data2/codex/work"))
os.environ.update(RESEARCH=str(root),WORK=str(work),REPOS=os.getenv("BAP1_REPOS","/data2/codex/repos"),
       MARINER=str(work/"environments/mariner_env"),PY=sys.executable)
study=root/"investigations/masking"
sys.path[:0]=[str(study),str(root/'code/core')]

import subprocess
text=(study/'prepare_ub.py').read_text()
earlier=text[:text.index('# Load our file')]+text[text.index("import share_trim"):]
earlier=earlier.replace(', TEMP\n',', TEMP\nfrom contrasts import GROUPS\n')
dest=Path('verification/external/iterations/59')
dest.mkdir(parents=True,exist_ok=True)
for tag,source,log in [('initial',earlier,'raw_ub_complete'),('corrected',text,'raw_ub_verify_files')]:
    digest=hashlib.sha256(source.encode()).hexdigest()
    assert digest==(root/'logs'/f'{log}.log').read_text().splitlines()[3].split()[0]
    out=dest/f'prepare_{tag}.txt'
    out.write_text(source)
    child=("import sys; from pathlib import Path; sys.path[:0]="+repr([str(study),str(root/'code/core')])+
        "; __file__="+repr(str(study/'prepare_ub.py'))+"; sys.argv=[__file__,'verify']; "+
        "exec(compile(Path("+repr(str(out))+").read_text(),__file__,'exec'))")
    result=subprocess.run([sys.executable,'-B','-c',child],capture_output=True,text=True)
    (dest/f'prepare_{tag}.log').write_text(result.stdout+result.stderr)
    print(tag,digest,result.returncode,(result.stdout+result.stderr).splitlines()[-1])
    if tag=='initial':
        assert result.returncode!=0 and "cannot import name 'GROUPS'" in result.stderr
    else:
        assert result.returncode==0 and 'Verified all 12' in result.stdout
