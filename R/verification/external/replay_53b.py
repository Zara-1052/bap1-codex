"""Verify the two reported Gao tests from the original workbooks.
Run with astra Python -B from research/R. Writes only go to new copies.
"""
from pathlib import Path
import hashlib,os,tempfile,sys
base=Path.cwd().parent
study=base/"investigations/sequence"
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path[:0]=[str(study),str(base/'code/core')]
initial=(base/'logs/sequence_scores.log').read_text()
final=(base/'logs/sequence_scores_v2.log').read_text()
source=(study/'preferences.py').read_text()
lines=source.splitlines(keepends=True)
a=next(s for s in initial.splitlines(keepends=True) if "assert (a.groupby" in s)
b=a.replace(".A.",".B.").replace("'C','T'","'A','G'")
before="".join(lines[:74]+[a,b]+lines[86:])
directory=Path("verification/external/iterations/53b")
directory.mkdir(exist_ok=True)
copy=Path(tempfile.mkdtemp(dir=directory,prefix="versions_"))
for text,log,name in [(before,initial,"initial"),(source,final,"final")]:
    digest=hashlib.sha256(text.encode()).hexdigest()
    assert digest in log
    print(name,digest)
    path=copy/(name+".py")
    path.write_text(text)
    ns=dict(__file__=str(path),__name__="replay")
    exec(compile(text,str(path),"exec"),ns)
    def save(df,path,**kw):
        df.to_csv(copy/(name+'_'+path.name),sep="\t",index=False,na_rep="NA",**kw)
    ns['write']=save
    ns['KEEP']=copy
    if name=="initial":
        try:
            ns["main"]()
        except AssertionError as error:
            current=error.__traceback__
            while current.tb_next:
                current=current.tb_next
            assert current.tb_lineno==75
            print("reproduced initial failure",current.tb_lineno)
        else:
            raise AssertionError("first check should fail")
    else:
        measured=ns["combined"]()
        measured.reset_index().to_parquet(copy/"raw.parquet",index=False)
        print(measured.shape)
print(copy)
