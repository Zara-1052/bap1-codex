"""Review-only replay of the two failed December 19 matching versions.
From research/R use astra Python -B. Restored sources have the hashes
in their logs. Fresh output paths are bound before calling the functions.
"""
import os,sys,tempfile,hashlib,shutil
from pathlib import Path
base=Path.cwd().parent
review=base/'reviews/match_audit'
private=Path("verification/external/iterations/55_failures").absolute()
private.mkdir(exist_ok=True)
folder=Path(tempfile.mkdtemp(dir=private,prefix="record_"))
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path[:0]=[str(review),str(base/"code/core")]
import extract
extract.S=Path(os.environ['WORK'])/'scratch/match_audit/dyads.npz'
extract.D=folder
shutil.copyfile(review/'extract.py',folder/'extract.py')
def restore(text,name,reason):
    log=(review/(name+'.log')).read_text()
    digest=hashlib.sha256(text.encode()).hexdigest()
    print(name,digest)
    assert digest in log and reason in log
    path=folder/(name+'.py')
    path.write_text(text)
    ns=dict(__file__=str(path),__name__='review')
    exec(compile(text,str(path),'exec'),ns)
    assert ns['D']==folder
    try:
        ns['main']()
    except ValueError as problem:
        print('Historical stop',problem)
        assert reason in str(problem)
    else:
        raise AssertionError("Expected recorded error")
audit=(review/'audit.py').read_text().replace('by_cell.isna().to_numpy().any()','by_cell.isna().any()')
restore(audit,'audit','The truth value of a Series is ambiguous')
pairs=(review/'pairs.py').read_text().replace('.rename(columns={"T7":"He_TAB7","W7":"He_WGBS7"})','')
pairs=pairs.replace('x.He_WGBS7','x.W7').replace('x.He_TAB7','x.T7')
restore(pairs,'pairs',"columns overlap but no suffix specified: Index(['T7']")
print('Verified both historical failures',folder)
