#!/usr/bin/env bash
# Verification only. Run from research/R with BAP1_BINS pointing to
# the 194 rebuilt signal tracks. Set BAP1_RUN_97C to a fresh label.
set -euo pipefail
: "${TMPDIR:=/data2/bap1-r/work/chromatin}"
: "${BAP1_WORK:=/data2/codex/work}"
: "${BAP1_BINS:?Use the regenerated 02b HDF5 directory}"
export TMPDIR BAP1_WORK BAP1_BINS
export RETICULATE_PYTHON="$BAP1_WORK/environments/astra/bin/python"
export PATH="$BAP1_WORK/environments/mariner_env/bin:$PATH"
export RETICULATE_USE_MANAGED_VENV=no UV_OFFLINE=1 PIP_NO_INDEX=1 PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BAP1_BIVALENT_CHECK=source1
project=$(pwd)
run=${BAP1_RUN_97C:-run1}
chapter=97_chromatin_discussion
v=verification/chromatin
proof="$project/$v/discussion/$run"
mkdir "$proof"
scratch=$(mktemp -d "$TMPDIR/discussion_XXXXXXXX")
export XDG_CACHE_HOME="$scratch/cache"
mkdir "$scratch/R"
echo "Start on $(date -u), working in $scratch"
df -h .
# All links live exclusively in the temporary replay. They expose
# completed upstream sections. No previous 97c tables or checks are
# present. The original records enter only the verification steps.
for d in shared 01_measurements 02_chromatin_signals 03_regions 10_rna \
  20_fragments 22_ubiquitin 23_active_domains 23_peak_coordinates \
  24_normalization 24_offsets 24_scale 25_assays 26_igg 27_esc 28_prc2 \
  28_specificity 29_chromhmm 29_coding 29_k36 29_parmar_method 29_polycomb \
  29_raw 29_residue 29_sides 29_timing 34_regional 39_contact_reviews \
  41_development 64_atac 65_gst_scale 65_histones 87_activity_history \
  87_activity_limits 91_alignment 94_scale_review; do
    ln -s "$project/$d" "$scratch/R/$d"
    echo "$d" >> "$proof/supplied.txt"
done
cp --parents "$chapter"/*.R "$scratch/R"
cd "$scratch/R"
Rscript -e 'print(sessionInfo()); for(p in c("data.table","dplyr","tidyr","xml2","jsonlite","GenomicRanges","reticulate")) print(c(p,as.character(packageVersion(p))))'
for section in "$chapter"/section_97c*.R; do
    date -u
    echo "Rscript $section"
    Rscript "$section"
done
cd "$project"
for d in discussion investigations reviews OPUS_REPORT.md; do
    ln -s "$project/../$d" "$scratch/$d"
done
cp --parents "$v"/check_97c*.R "$v"/check_97c05b_sources.py \
    "$v"/compare_{printed,tables}.R "$v"/discussion/check_display.R "$scratch/R"
mkdir -p "$scratch/R/verification/external/iterations"
ln -s "$project/verification/external/iterations/87u" "$scratch/R/verification/external/iterations/87u"
cd "$scratch/R"
find "$chapter" "$v" -type f \( -name '*.py' -o -name '*.R' \) -print0 |
  sort -z | xargs -0 sha256sum > "$proof/code.sha256"
echo "$RETICULATE_PYTHON $v/check_97c05b_sources.py"
"$RETICULATE_PYTHON" "$v/check_97c05b_sources.py"
for section in "$v"/check_97c*.R; do
    date -u
    echo "Rscript $section"
    Rscript "$section"
done
"$RETICULATE_PYTHON" - "$project" "$proof" <<'PY'
from pathlib import Path
import sys, gzip, hashlib, csv
project,proof=map(Path,sys.argv[1:])
analysis=Path("97_chromatin_discussion/tables")
verification=Path("verification/chromatin")
def signature(path):
    read=gzip.open if path.name.endswith(".gz") else open
    digest=hashlib.sha256()
    with read(path,"rb") as f:
        for chunk in iter(lambda:f.read(1048576),b""):
            digest.update(chunk)
    return digest.hexdigest()
files=sorted(analysis.glob("*"))
old={p.relative_to(project) for p in (project/analysis).glob("*")}
if set(files)!=old: raise RuntimeError("Unexpected analysis table set "+repr(set(files)^old))
print(len(files),"fresh tables and R objects",flush=True)
files+=sorted(verification.glob("discussion/97c*.tsv"))
files+=sorted(verification.glob("discussion/source1/*"))
files+=sorted(verification.glob("fields/97c*.tsv"))
errors=[]
with (proof/"outputs.tsv").open("w") as f:
    rows=csv.writer(f,delimiter="\t",lineterminator="\n")
    rows.writerow(("file","uncompressed_sha256","first_sha256","same"))
    for p in files:
        a,b=signature(p),signature(project/p)
        rows.writerow((str(p),a,b,a==b))
        if a!=b: errors.append(str(p))
print(len(files),"files compared,",len(errors),"different")
if errors: raise RuntimeError("Changed files "+repr(errors))
PY
echo "Finished on $(date -u)"

