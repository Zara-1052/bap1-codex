# Reference replay only. Copy imported dependencies privately and
# capture each fitted chromosome and each lag mask in memory.
from pathlib import Path
import os, sys, inspect, importlib, shutil, tempfile
import numpy as np
import pandas as pd


def private_neighbors(research, work, repos):
    source = Path(research).resolve()
    private = Path(tempfile.mkdtemp(prefix='partners_grid_'))
    os.environ.update(RESEARCH=str(source),WORK=str(work),REPOS=str(repos),
                      PC=str(private),PCWORK=str(private),PYTHONDONTWRITEBYTECODE='1')
    sys.dont_write_bytecode = True
    modules = ['helpers','anchors','neighborhood','screen','models','branches','forecast',
               'k36split','gene_units','genes_link','scales','partners']
    for folder,files in [(source/'code/core',['common','measure','track_catalog','regions']),
                         (source/'investigations/polycomb/code',modules)]:
        for name in files:
            shutil.copyfile(folder/f'{name}.py',private/f'{name}.py')
    shutil.copyfile('verification/contacts/29n01_failed.py.txt',private/'partners_first.py')
    sys.path.insert(0,str(private))
    retained = Path(work)/'retained/polycomb'
    for name in ['partners','partners_first']:
        module = importlib.import_module(name)
        module.write = lambda *args,**kwargs: None
    for name in ['neighborhood','anchors']:
        sys.modules[name].RET = retained  # these functions only read their measured assay tables
    return str(retained)


def source_preferences():
    module = importlib.import_module('partners')
    first = importlib.import_module('partners_first')
    try:
        first.make_features('training')
    except AssertionError as error:
        print('Early selection stopped at',error)
        assert str(error)=="('chr1', 7818, (7819, 80, 6))"
    else:
        raise RuntimeError("The first recorded assertion unexpectedly passed")
    # The first function call holds the arrays as modified in place
    # by the subsequent known[left] and known[right] requirement.
    result = {}
    reference = module.preferences
    def record(v,side,ids,d):
        caller = inspect.currentframe().f_back.f_locals
        value = reference(v,side,ids,d)
        tag = caller['chrom']+' '+caller['tag']
        if tag not in result:
            result[tag] = {k:[] for k in ['observed','usable','replicated','displace','remote']}
        item = result[tag]
        if ids is caller['center']:
            for key,values in zip(['observed','usable','replicated'],value):
                item[key].append(values)
        else:
            item[caller['origin']].append(value[0])
        return value
    module.preferences = record
    try:
        module.make_features('all')
    finally:
        module.preferences = reference
    return {key:{k:np.concatenate(arrays,axis=1) for k,arrays in group.items()} for key,group in result.items()}


def chromosome_predictions(group,retained):
    module = importlib.import_module('partners')
    models = importlib.import_module('models')
    # This stage only reads the two already supplied Parquet tables.
    # Its three text-output requests are handled by the no-op above.
    module.RET = Path(retained)
    saved = {}
    predict = models.predict
    def capture(train,test,fields,targets,nonlinear=False):
        caller = inspect.currentframe().f_back.f_locals
        method,fold,adjust,signal,design = [caller[k] for k in ['lang','i','nm','test','k']]
        id = ' '.join([str(fold),adjust])
        name = signal+' '+design
        if method not in saved:
            saved[method] = {'rows':caller['a'][['landmark','chrom','me3_b_d','me3_a_d']].copy(),
                             'values':{},'predictors':{}}
        record = saved[method]
        if id not in record['values']:
            record['values'][id] = {}
            record['predictors'][id] = {}
        if name not in record['values'][id]:
            record['values'][id][name] = np.full(len(caller['a']),np.nan)
            record['predictors'][id][name] = fields
        result = predict(train,test,fields,targets,nonlinear)
        record['values'][id][name][test.index.to_numpy()] = result.ravel()
        return result
    models.predict = capture
    try:
        module.analyze(group)
    finally:
        models.predict = predict
    for item in saved.values():
        for design,values in item['values'].items():
            item['values'][design] = pd.DataFrame(values)
            assert not item['values'][design].isna().any().any()
    return saved
