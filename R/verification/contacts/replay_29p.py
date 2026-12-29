# Isolate the old pre-pruning calls, the unreported candidate rows and
# controls. No original program is executed at its recorded destination.
from pathlib import Path
import os, sys, shutil, tempfile, importlib, inspect
import numpy as np
import pandas as pd


def original_geometry(research, work, repos):
    original = Path(research).resolve()
    study = original / 'investigations/polycomb'
    source = study / 'code'
    retained = Path(work) / 'retained/polycomb'
    private = Path(tempfile.mkdtemp(prefix='pif_frames_'))
    os.environ.update(RESEARCH=str(original), WORK=str(work), REPOS=str(repos),
                      PC=str(private), PCWORK=str(private), TMPDIR=str(private),
                      PYTHONDONTWRITEBYTECODE='1')
    sys.dont_write_bytecode = True
    for root, names in [(original/'code/core', ['common','measure','track_catalog','regions']),
                        (source, ['helpers','anchors','zic_contacts','pif_frames'])]:
        for name in names:
            shutil.copyfile(root/f'{name}.py', private/f'{name}.py')
    shutil.copyfile(study/'logs/pif_frames_initial.py.txt', private/'pif_old.py')
    sys.path.insert(0,str(private))
    observed = {}
    try:
        current = importlib.import_module('pif_frames')
        first = importlib.import_module('pif_old')
        # Only the pure selection functions are invoked. Prevent writing
        # via the common output API, even to the isolated copy.
        def deny(*args, **kwargs):
            raise RuntimeError("unexpected write from original program")
        for module in (first, current):
            module.write = deny
            module.TAB = study/'results'
            module.RET = retained
            module.PUB = retained/'riegman'
        pairs = current.baits()
        observed['coding'] = pairs[['interaction_ID','tss','multiple_tss','gene','bait']]
        shared = current.valid_grids()
        collect = current.find_overlaps
        def record(a,b):
            result = collect(a,b)
            caller = inspect.currentframe().f_back
            if caller.f_code.co_name == 'peak_loci':
                data = caller.f_locals
                i,j = result.T
                fields = ['id','center','priority','accessibility','distance_tss','cgi','distal']
                hits = data['x'].iloc[j][fields].reset_index(drop=True)
                hits['interaction_ID'] = data['y'].iloc[i].interaction_ID.to_numpy()
                observed[data['kind']+'_possible'] = hits
            return result
        current.find_overlaps = record
        previous = None
        for panel in ['P7','ub']:
            incoming = current.peak_loci(pairs,panel)
            observed[panel+'_range'] = incoming[['interaction_ID','cluster','distance','partner','right','id']]
            retained_rows, _ = current.subset(incoming,shared,panel)
            assignments = []
            for chrom, rows in incoming.groupby("chrom"):
                for mode in current.CONTROL:
                    a,b,mask = current.shift_indices(rows,shared[chrom],mode)
                    assignments.append(pd.DataFrame(dict(interaction_ID=np.repeat(rows.interaction_ID.to_numpy(),6),
                       control=mode,shift=np.tile(current.SHIFTS,len(rows)),bin1=a.ravel(),bin2=b.ravel(),
                       eligible=mask.ravel())))
            observed[panel+'_controls'] = pd.concat(assignments,ignore_index=True)
            try:
                first.signals(panel,retained_rows)
            except AssertionError as error:
                if panel!='ub': raise
                previous = str(error.__traceback__.tb_next.tb_lineno)
                print('Historical accessibility assertion fails for',panel,'at line',previous)
        assert previous=='96'
        return observed
    finally:
        sys.path.pop(0)
