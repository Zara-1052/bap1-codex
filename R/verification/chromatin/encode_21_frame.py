"""Serialize an R-computed table in memory in the original Parquet format.

All assignments, observations, transformations, row order and column
names come from R. Use the Python writer solely for storage types and
metadata. This module does not read reference files.
"""
from hashlib import sha256
from io import BytesIO
import numpy as np
import pandas as pd


def encode(columns, text, integer):
    types = dict.fromkeys(text, object)
    types.update(dict.fromkeys(integer, np.int64))
    data = pd.DataFrame({label: np.asarray(values, dtype=types.get(label, np.float32))
                         for label,values in columns.items()})
    with BytesIO() as out:
        data.to_parquet(out, compression="zstd", index=False)
        size = out.tell()
        digest = sha256(out.getvalue()).hexdigest()
    return dict(bytes=size, sha256=digest)
