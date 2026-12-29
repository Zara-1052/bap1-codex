"""Verification only. Isolate the read-only Polycomb modules and divert table writes.

Use the original region, signal and publication files as inputs. Leave unselected
programs behind. This module never invokes an entry point on import.
"""
from pathlib import Path
import hashlib
import os
import sys
import tempfile

R = Path.cwd().parent
P = R / "investigations/polycomb"
W = Path(os.environ.get("BAP1_WORK", "/data2/codex/work"))
os.environ.update(RESEARCH=str(R), WORK=str(W), PC=str(P), PCWORK=str(W / "retained/polycomb"),
                  REPOS=os.environ.get("BAP1_REPOS", "/data2/codex/repos"))
scratch = Path(tempfile.mkdtemp(prefix="panel29_", dir=os.environ["TMPDIR"]))
sys.path.insert(0, str(scratch))


def stage(names, origin=P / "code"):
    for name in names.split():
        source = origin / (name + ".py")
        raw = source.read_bytes()
        print("source", source, hashlib.sha256(raw).hexdigest())
        (scratch / source.name).write_bytes(raw)


def retained_panels(extra=""):
    stage("common measure regions track_catalog", R / "code/core")
    stage("helpers anchors neighborhood screen models branches forecast k36split gene_units " + extra)
    import common

    def save_table(table, path, **kwargs):
        destination = scratch / Path(path).name
        table.to_csv(destination, sep="\t", index=False, na_rep="NA", **kwargs)

    common.write = save_table
    return scratch
