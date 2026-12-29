#!/usr/bin/env bash
# Verification only. No original project location is written.
set -euo pipefail
: "${TMPDIR:=/data2/bap1-r/work/chromatin}"
: "${BAP1_WORK:=/data2/codex/work}"
export TMPDIR OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py="$BAP1_WORK/environments/astra/bin/python"
target=$(mktemp -d "$TMPDIR/matrix_replay_XXXXXXXX")
out="verification/chromatin/${BAP1_PARMAR_JOIN:-validation_run1}"
mkdir "$out"
cp ../reviews/opus_audit/parmar_method/code/{fast_tally,tally_matrix}.py "$target"
sha256sum "$target"/*.py
# Three aliases of the actual first chunk, all confined to the replay.
cp 29_parmar_method/tables/deepTools/validation.mat.gz "$target/chunk_0.mat.gz"
cp 29_parmar_method/tables/validation.bed "$target/chunk_0"
for k in 1 2 3; do ln -s chunk_0.mat.gz "$target/chunk_$k.mat.gz"; done
"$py" -I "$target/tally_matrix.py" "$target" "$out/out"
"$py" -I "$target/fast_tally.py" "$target/chunk_0" "$out/fast.tsv.gz"
# Replay the short comparison from the shell source against these
# freshly generated inputs. Only the output path and prefix change.
"$py" - "$out" <<'PY'
from pathlib import Path
import sys
path = Path(sys.argv[1]).resolve()
text=Path("../reviews/opus_audit/parmar_method/code/run_validation.sh").read_text()
command=text.split("<<PYEOF\n",1)[1].split("\nPYEOF",1)[0]
assert command.count("$S/")==2 and command.count(".read_csv(")==2
command=command.replace("$S/cm/out_",str(path)+"/out_").replace("$S/fast",str(path)+"/fast")
env={}
exec(compile(command,"run_validation.sh[comparison]","exec"),env)
env["pd"].DataFrame(env["rel"],columns=env["L"]).assign(key=env["m"]["key"]).to_csv(
   path/"relative.tsv",index=False,sep="\t")
PY

