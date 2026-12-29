# Inspect source-model rows and coefficients not stored in the public
# tables. Only the in-memory functions in isolated copies are called.
from pathlib import Path
import os, sys, shutil, tempfile, importlib, inspect
import numpy as np
import pandas as pd


def load_private_program(research, work, repos):
    original = Path(research).resolve()
    study = original/'investigations/polycomb'
    private = Path(tempfile.mkdtemp(prefix='pif_tests_'))
    os.environ.update(RESEARCH=str(original), WORK=str(work), REPOS=str(repos),
                      PC=str(private), PCWORK=str(private), TMPDIR=str(private),
                      PYTHONDONTWRITEBYTECODE='1')
    sys.dont_write_bytecode = True
    for root, names in [(original/'code/core', ['common','measure','track_catalog','regions']),
                        (study/'code', ['helpers','anchors','zic_contacts','pif_frames','pif_test',
                                        'pif_spread','pif_compare','pif_tail'])]:
        for name in names:
            shutil.copyfile(root/f'{name}.py',private/f'{name}.py')
    shutil.copyfile(study/'logs/pif_spread_first.py.txt',private/'pif_spread_first.py')
    sys.path.insert(0,str(private))
    module = importlib.import_module('pif_test')
    # The input frames are reads. Save functions and all destinations
    # remain disabled before any stage runs.
    def disabled(*args,**kwargs):
        raise RuntimeError("Unexpected source write")
    module.write = disabled
    module.PUB = Path(work)/'retained/polycomb/riegman'
    return module


def source_regressions(group):
    module = importlib.import_module('pif_test')
    data,maps = module.load(group)
    store = {'sites': {}, 'predictors': {}, 'coefficients': {}, 'omissions': {}, 'paired': {}}
    # At the first chromosome interval every coefficient and every
    # leave-one-chromosome-out block are available in the source frame.
    original = module.jack
    def record(block,center):
        caller = inspect.currentframe().f_back
        state = caller.f_locals
        if caller.f_code.co_name=='joint':
            tag = state['panel']+' '+state['model']
            if tag not in store['sites']:
                store['sites'][tag] = state['i']+1
                store['predictors'][tag] = pd.DataFrame(state['a'],columns=state['z'].columns)
                store['coefficients'][tag] = state['beta']
                store['omissions'][tag] = state['block']
        if caller.f_code.co_name=='pair_tests':
            tag = ' '.join(state[k] for k in ['panel','score','method','name'])
            store['paired'][tag] = np.array(block)
        return original(block,center)
    module.jack = record
    try:
        module.joint(data,maps)
        module.pair_tests(data,maps)
        print(group, len(store['sites']),"models and",len(store['paired']),"paired omission sets")
        return store
    finally:
        module.jack = original
