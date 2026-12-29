# Specialized renderer used by 31q6. Only the workbook layout is
# reused. No historical comparisons or placement values are loaded.
from pathlib import Path
import importlib.util
import shutil
import tempfile
import sys
import pandas as pd

def save_historical_workbook(directory):
    out = Path(directory).resolve()
    scratch = Path(tempfile.mkdtemp(prefix='comparison_workbook_'))
    code = scratch/'comparisons.py'
    shutil.copyfile('../paper/comparisons.py',code)
    spec = importlib.util.spec_from_file_location('comparison_layout',code)
    layout = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(layout)
    layout.REV = scratch
    placement = scratch/'paper_null_critique'
    placement.mkdir()
    shutil.copyfile(out/'placement.tsv',placement/'same_support.tsv')
    layout.HERE = out
    layout.workbook(pd.read_table(out/'workbook.tsv'))
