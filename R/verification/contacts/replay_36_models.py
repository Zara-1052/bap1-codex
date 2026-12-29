# Isolated source-stage checks. Intercept the original contact models at
# simulation, assignment and prediction boundaries that were not archived.
# No source file or archived result is opened for writing.
from pathlib import Path
import importlib
import inspect
import os
import shutil
import sys
import tempfile
import numpy as np
import pandas as pd


def source_fits(folder, work):
    study = Path(folder).resolve()
    path = Path(work)
    private = Path(tempfile.mkdtemp())
    modules = ['common','profiles','statistics3d','maturation','omics','conditional',
               'comparator_explain','reference_prediction','matching']
    for name in modules:
        shutil.copyfile(study/'code'/f'{name}.py', private/f'{name}.py')
    saved = os.environ.copy()
    os.environ.update(A=str(private), W=str(path/'retained/architecture'), T=str(private),
                        D=str(path/'downloads/nuclear'), WORK=str(path), RESEARCH=str(study.parents[1]))
    sys.path.insert(0, str(private))
    outputs = {}
    try:
        def read(name):
            return pd.read_csv(study/'results'/name, sep='\t')
        def save_only_in_memory(data, name):
            outputs['summary_'+name] = data
        for name in modules:
            module = importlib.import_module(name)
            module.read = read
            module.write = save_only_in_memory
        regression = sys.modules['conditional'].crosspred
        def capture(y, x, chrom, method, penalty):
            args = inspect.currentframe().f_back.f_locals
            if 'con' in args:
                label = '__'.join(args[k] for k in ['name','label','source','method','con'])
            else:
                key = args['model']+'_'+args['algorithm']
                label = key+('_plus' if key+'_start' in outputs else '_start')
            estimate = regression(y,x,chrom,method,penalty)
            outputs[label] = estimate
            return estimate
        for name in ('comparator_explain','reference_prediction'):
            module = sys.modules[name]
            module.crosspred = capture
            module.run()
        matching = sys.modules['matching']
        assign = matching.linear_sum_assignment
        decisions = []
        def record(cost):
            data = inspect.currentframe().f_back.f_locals
            d,high,low = data['d'],data['high'],data['low']
            i,j = assign(cost)
            selected = np.zeros_like(data['accept'],dtype=bool)
            selected[i,j] = data['accept'][i,j]
            decisions.append(pd.DataFrame(dict(form=data['form'],chrom=data['c'],
                    gain_idx=np.repeat(d.index.to_numpy()[high],len(low)),
                    loss_idx=np.tile(d.index.to_numpy()[low],len(high)),
                    distance=data['dist'].ravel(),eligible=data['accept'].ravel(),
                    selected=selected.ravel())))
            return i,j
        matching.linear_sum_assignment = record
        d = matching.features()[0]
        n = read('site_counts.tsv').set_index('idx').loc[d.index].n_common
        d = d[n>=100]
        for form in ('mid','early','late'):
            matching.match(d,form)
        outputs['decisions'] = pd.concat(decisions, ignore_index=True)
        return outputs
    finally:
        sys.path.pop(0)
        for name in ('A','W','T','D','WORK','RESEARCH'):
            if name in saved:
                os.environ[name] = saved[name]
            else:
                os.environ.pop(name,None)
