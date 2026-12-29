# Verification only. Use isolated source copies to recover the original
# single-precision profiles, which did not survive as individual files.
from pathlib import Path
import os
import shutil
import sys
import tempfile
import importlib
import hashlib
import pandas as pd
import numpy as np


def source_edges(source, work, channel):
    study = Path(source).resolve()
    work = Path(work)
    private = Path(tempfile.mkdtemp())
    for name in ('common','profiles','statistics3d','maturation','contact'):
        shutil.copyfile(study/'code'/f'{name}.py', private/f'{name}.py')
    saved = os.environ.copy()
    os.environ.update(A=str(private), W=str(work/'retained/architecture'), T=str(private),
                        D=str(work/'downloads/nuclear'), WORK=str(work), RESEARCH=str(study.parents[1]))
    sys.path.insert(0, str(private))
    try:
        source = importlib.import_module('contact')
        def deny(*args, **kwargs):
            raise RuntimeError('Unexpected attempt to write through original module')
        for name in ('common','profiles','statistics3d','maturation','contact'):
            sys.modules[name].write = deny
        d = pd.read_csv(study/'results/reference.tsv.gz', sep='\t').set_index('idx').query('valid')
        i, j, strata, addresses, _ = source.edges(d, channel)
        rows = []
        for version, names in [('external',source.EXTERNAL),
                               ('raw',source.LIB+source.CHD), ('balanced',source.LIB+source.CHD)]:
            for sample in names:
                counts = source.packed(sample, version == 'balanced')
                score,_ = source.normalize(i,j,strata,counts[addresses].astype(float),len(d))
                stored = score.astype('<f4')
                sha = hashlib.sha256(stored.tobytes()).hexdigest()
                rows.append([channel,version,sample,len(score),sha])
        return pd.DataFrame(rows, columns=['channel','version','sample','n','sha256'])
    finally:
        sys.path.pop(0)
        for name in ('A','W','T','D','WORK','RESEARCH'):
            if name in saved:
                os.environ[name] = saved[name]
            else:
                os.environ.pop(name, None)
