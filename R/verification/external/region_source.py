"""Verification only. Expose the original functions on supplied arrays.
No original command entry points, writes, or output folders are invoked.
"""
from pathlib import Path
from itertools import product
import ast, hashlib, os
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge

study=Path('../investigations/discordance')
code=study/'code'
AUTO=[f'chr{i}' for i in range(1,20)]

def read_functions(filename,constants,names):
    src=(code/filename).read_text()
    print(filename,hashlib.sha256(src.encode()).hexdigest(),flush=True)
    tree=ast.parse(src)
    body=[]
    for statement in tree.body:
        if isinstance(statement,ast.Assign) and getattr(statement.targets[0],'id','') in constants:
            body.append(statement)
        if isinstance(statement,ast.FunctionDef) and statement.name in names:
            body.append(statement)
    assert len(body)==len(constants)+len(names)
    exec(compile(ast.Module(body=body,type_ignores=[]),str(code/filename),'exec'),globals())

read_functions('regional_data.py',['FIELDS','RNA'],[])
read_functions('regional_model.py',['TARGETS','TREE','CONTEXT','MARKS'],
               ['data','features','prepare','standardized_predict','loss_summary'])
class RegionObject:
    def __init__(self,path):self.path=Path(path)
    def __truediv__(self,file):
        assert file=='regional.parquet'
        return self.path

def load_original(path):
    global TAB,original
    TAB=RegionObject(path)
    original=data()

def cohort_inputs(cohort,columns,targets):
    z=prepare(original,cohort,list(columns),list(targets))
    return z[list(dict.fromkeys(['chrom','start','end','chr_n']+list(columns)+list(targets)))]

def predict_linear(cohort,mode,extra):
    models,contrasts=features(original,mode)
    targets=TARGETS if cohort in ['all','local'] else TARGETS[:4]
    if extra:targets=[k for k in targets if k!='all_CAC_diff']
    comparisons=[row for row in contrasts if ('CAC' in row[2])==extra]
    chosen=sorted({key for row in comparisons for key in row[:2]})
    sets={key:models[key] for key in chosen}
    columns=list(dict.fromkeys(sum(sets.values(),[])))
    z=prepare(original,cohort,columns,targets)
    return standardized_predict(z,sets,targets)
