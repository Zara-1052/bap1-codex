# Load this after replay_29p_models.py. The source stage is already
# in a private directory. Keep the duplicate file outputs in memory.
import numpy as np
import pandas as pd
import inspect, importlib, contextlib, io


def original_subsets(group):
    reference = importlib.import_module('pif_test')
    direct = importlib.import_module('pif_compare')
    large = importlib.import_module('pif_tail')
    d,y = reference.load(group)
    x = direct.ac_splits(d)
    out = {'splits':x[['panel','key','id','cluster','ac_before','ac_after','baseline_before','baseline_after']],
           'large':{},'direct':{},'large_blocks':{},'direct_blocks':{},'large_ids':{},'direct_ids':{}}
    def capture_a(z):
        state = inspect.currentframe().f_back.f_locals
        name = ' '.join(state[k] for k in ['panel','score','group'])
        key = name+' '+state['indicator']+' '+state['readout']
        if name not in out['direct_ids']:
            out['direct_ids'][name] = np.column_stack([state[k] for k in 'ijkl'])+1
        out['direct'][key] = z
        if state['vals']:
            out['direct_blocks'][key] = np.array(state['vals'])
        return reference.age_effects(z)
    def capture_b(z):
        state = inspect.currentframe().f_back.f_locals
        name = ' '.join(state[k] for k in ['panel','score','name'])
        key = name+' '+state['method']+' '+state['f']
        if name not in out['large_ids']:
            out['large_ids'][name] = np.column_stack([state[k] for k in 'hl'])+1
        out['large'][key] = z
        if state['extra']:
            out['large_blocks'][key] = np.array(state['vals'])
        return reference.age_effects(z)
    direct.age_effects = capture_a
    large.age_effects = capture_b
    large.write = lambda *args,**kwargs: None
    direct.contrasts(x,y['ice'])
    with contextlib.redirect_stdout(io.StringIO()):
        large.run(group)
    return out


def original_spread():
    old = importlib.import_module('pif_spread_first')
    current = importlib.import_module('pif_spread')
    old.write = current.write = lambda *args,**kwargs: None
    try:
        old.main()
    except NameError as error:
        assert error.name=='combinations'
        print("Reproduced missing combinations in the first allocation attempt")
    else:
        raise RuntimeError("The saved initial attempt unexpectedly ran")
    out = {}
    assign = current.assignments_permutation
    def keep(z):
        state = inspect.currentframe().f_back.f_locals
        v = assign(z)
        name = ' '.join(state[k] for k in ['panel','score','age'])
        out[name] = v
        return v
    current.assignments_permutation = keep
    with contextlib.redirect_stdout(io.StringIO()):
        current.main()
    return out
