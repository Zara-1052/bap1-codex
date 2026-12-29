"""Verification only. Replay both spatial versions against the original R-panel inputs.
Use astra Python -B from research/R. Redirect every output before calling run.
"""
from pathlib import Path
import sys,hashlib,os,tempfile
base=Path.cwd().parent
src=base/'investigations/regulatory_dna'
os.environ.update(RESEARCH=str(base),WORK="/data2/codex/work",REPOS="/data2/codex/repos")
sys.path[:0]=[str(src),str(base/'code/core')]
from match import *
import pandas as pd
source=(src/'geography.py').read_text()
version=source.splitlines(keepends=True)
first="".join(version[:72]+version[75:])
where=Path('verification/external/iterations/55_locations').absolute()
where.mkdir(exist_ok=True)
attempt=Path(tempfile.mkdtemp(dir=where,prefix="replay_"))
for text,name in [(first,'regulatory_ub_part1'),(source,'regulatory_ub_paired_part1')]:
    digest=hashlib.sha256(text.encode()).hexdigest()
    assert digest in (base/f'logs/{name}.log').read_text()
    print(name,digest)
    target=attempt/(name+".py")
    target.write_text(text)
    namespace=dict(__file__=str(target),__name__="replay")
    exec(compile(text,str(target),"exec"),namespace)
    namespace['TAB']=attempt
    if text==first:
        try:
            namespace["run"]()
        except AttributeError as exc:
            assert "ub_loss" in str(exc)
            at=exc.__traceback__
            while at.tb_next and at.tb_next.tb_frame.f_code.co_filename==str(target):
                at=at.tb_next
            assert at.tb_lineno==51
            print(at.tb_lineno,str(exc))
        else:
            raise AssertionError("expected missing column failure")
    else:
        x=namespace['load']()
        m,features=namespace['geography'](x)
        m.insert(0,"site",m.index)
        m.to_parquet(attempt/"regions.parquet",index=False,compression='zstd')
        print("Full reference mapping",m.shape)
print(attempt)
