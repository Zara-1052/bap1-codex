# verification/rna/replay_69gd_probes.py
# From research/R, use astra Python with TMPDIR under the private workspace.
# Replay the exact compiled mapper on all surviving unselected pairs. Outputs
# are verification targets only. The full archives are absent, no retrieval.
import ctypes
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

research = Path.cwd().parent
source = research/'investigations/granule_dna'
work = Path(os.getenv('BAP1_WORK','/data2/codex/work'))
input_dir = work/'retained/granule_dna'
stage = Path(tempfile.mkdtemp(prefix='granule_build_'))
out = Path(os.getenv('GRANULE_REPLAY','verification/rna/iterations/granule/probes'))
out.mkdir(parents=True,exist_ok=False)
subprocess.run(['bash',str(source/'build.sh')],check=True,
               env=dict(os.environ,RESEARCH=str(research),WORK=str(stage)))
so = stage/'retained/granule_dna/oriented.so'
assert so.read_bytes()==(input_dir/'oriented.so').read_bytes()
print('Build reproduced',hashlib.sha256(so.read_bytes()).hexdigest(),flush=True)
engine=ctypes.CDLL(str(so))
engine.load_reference.argtypes=[ctypes.c_char_p, ctypes.c_char_p]
engine.load_reference.restype=None
engine.analyze.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_char_p,ctypes.c_int]
engine.analyze.restype=ctypes.c_int
engine.load_reference(os.fsencode(work/'reference_data/mm10.fa'),
                      os.fsencode(work/'retained/tet_reference/unique40.bin'))
for number in range(38318573,38318581):
    run='SRR'+str(number)
    p=input_dir/'blocks'/run/'1'
    dst=out/run
    dst.mkdir()
    with (p/'probe.tab').open('rb') as handle:
        status=engine.analyze(handle.fileno(),1,16384,os.fsencode(dst),16384)
    assert status==0
    assert (dst/'probe.tab').read_bytes()==(p/'probe.tab').read_bytes()
    assert (dst/'crosscheck.tsv').read_bytes()==(p/'crosscheck.tsv').read_bytes()
    for chrom in range(1,20):
        f=f'chr{chrom}.ev'
        data=(dst/f).read_bytes()
        assert len(data)>0 and len(data)%8==0
        with (p/f).open('rb') as whole:
            assert data==whole.read(len(data))
    print(run,'all crosschecks and 19 binary prefixes exact',flush=True)
