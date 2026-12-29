# Verification only. Replay the original read-only data preparation with
# isolated copies, stopping before the first fit or source output write.
from pathlib import Path
import importlib
import inspect
import os
import shutil
import sys
import tempfile
import numpy as np


def original_design(folder, work):
    study = Path(folder).resolve()
    work = Path(work)
    saved = os.environ.copy()
    private = Path(tempfile.mkdtemp())
    for name in ('common','profiles','statistics3d','maturation','omics','conditional'):
        shutil.copyfile(study/'code'/f'{name}.py', private/f'{name}.py')
    # The only production-style path is the read function. No result
    # generation can reach the original destination.
    os.environ.update(A=str(private), W=str(work/'retained/architecture'), T=str(private),
                        D=str(work/'downloads/nuclear'), WORK=str(work), RESEARCH=str(study.parents[1]))
    sys.path.insert(0, str(private))
    try:
        module = importlib.import_module('conditional')
        common = importlib.import_module('common')
        common.OUT = study/'results'
        def deny(*args, **kwargs):
            raise RuntimeError('Unexpected original write')
        for name in ('common','profiles','statistics3d','maturation','omics','conditional'):
            sys.modules[name].write = deny
        d,a,e,M,b = module.features()
        output = dict(idx=d.index.to_numpy())
        for label in e:
            for field in e[label]:
                output[f'{label}__{field}'] = e[label][field]
        class Captured(Exception):
            pass
        def take_inputs(*args, **kwargs):
            frame = inspect.currentframe().f_back
            for key,x in frame.f_locals['cols'].items():
                output[f'input__{key}'] = np.atleast_2d(x).reshape(len(d), -1)
            raise Captured
        module.crosspred = take_inputs
        try:
            module.predictive(d,a,e)
        except Captured:
            pass
        assert 'input__seq' in output
        return output
    finally:
        sys.path.pop(0)
        os.environ.clear()
        os.environ.update(saved)
