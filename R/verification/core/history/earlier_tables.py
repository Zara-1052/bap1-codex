# Run locally with astra -B from research/R. Read-only access to the
# specific commit. Never use the working tree as a destination.
from pathlib import Path
import csv,hashlib,subprocess
directory=Path('verification/core/history')
dest=directory/'a95f96c2'
dest.mkdir(exist_ok=True)
def git(*args):
    return subprocess.check_output(['git','--no-pager','--no-optional-locks','-C','..',*args])
tag=git('rev-parse','a95f96c2^{commit}').decode().strip()
program='investigations/development/code/external_contrasts.py'
version=git('rev-parse',tag+':'+program).decode().strip()
assert version.startswith('bd9ec65fc2')
script=git('cat-file','blob',version)
for panel in ('zic','frank'):
    log=Path('../logs',panel+'_contrast.log')
    assert hashlib.sha256(script).hexdigest()+'  research/'+program in log.read_text()
with (directory/'development_archive.tsv').open('w') as out:
    w=csv.writer(out,delimiter='\t',lineterminator='\n')
    w.writerow(['commit','program','file','object','sha256','bytes'])
    for panel in ('zic','frank'):
        for suffix in ('tracks','contrasts','interactions','CG','CG_libraries'):
            name=panel+'_'+suffix+'.tsv.gz'
            obj=git('rev-parse',tag+':investigations/development/results/'+name).decode().strip()
            data=git('cat-file','blob',obj)
            target=dest/name
            if target.exists():assert target.read_bytes()==data
            else:
                with target.open('xb') as f:f.write(data)
            w.writerow([tag,version,name,obj,hashlib.sha256(data).hexdigest(),len(data)])
            print(name,len(data),obj)
