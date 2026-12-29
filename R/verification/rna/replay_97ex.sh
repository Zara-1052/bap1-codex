#!/usr/bin/env bash
# From research/R in mariner_env   bash verification/rna/replay_97ex.sh
# Isolated connected verification only. The numbered sections themselves
# run with ordinary Rscript. Keep the registered input chapters fixed.
set -euo pipefail
set -x
work="${TMPDIR:?set a private TMPDIR on the translation volume}"
case "$work" in
  /data2/bap1-r/*) ;;
  *) echo 'Choose a fresh private TMPDIR in the translation workspace'; exit 1 ;;
esac
replay="$(mktemp -d "$work/explanations_replay.XXXXXXXX")"
chapter=97_explanations
mkdir -p "$replay/$chapter"/{historical,support,tables,figures}
# Change only the chapter path literal. This directs both new products
# and all reads of newly generated tables to the fresh destination.
cp "$chapter"/support/conway_panel_b.tsv "$replay/$chapter/support"
for f in "$chapter"/section_97ex*.R "$chapter"/historical/section_97ex*.R; do
  sed "s|\"$chapter/|\"$replay/$chapter/|g" "$f" > "$replay/$f"
done
test -z "$(ls -A "$replay/$chapter/tables")"
Rscript "$replay/97_explanations/section_97ex01_tissue_and_strands.R"
Rscript "$replay/97_explanations/section_97ex02_strand_slopes.R"
Rscript "$replay/97_explanations/section_97ex03_preferred_strand.R"
Rscript "$replay/97_explanations/section_97ex04_matched_windows.R"
Rscript "$replay/97_explanations/section_97ex05_spatial_support.R"
Rscript "$replay/97_explanations/section_97ex06_normal_profiles.R"
Rscript "$replay/97_explanations/section_97ex07_four_peak_groups.R"
Rscript "$replay/97_explanations/section_97ex08_gene_and_peak_amounts.R"
Rscript "$replay/97_explanations/section_97ex09_two_parts_of_a_gene.R"
Rscript "$replay/97_explanations/section_97ex10_acquisition_fraction.R"
Rscript "$replay/97_explanations/section_97ex11_regional_predictors.R"
Rscript "$replay/97_explanations/section_97ex12_distant_contacts.R"
Rscript "$replay/97_explanations/section_97ex13_active_and_quiet.R"
Rscript "$replay/97_explanations/section_97ex14_external_deletion.R"
Rscript "$replay/97_explanations/section_97ex15_summit_changes.R"
Rscript "$replay/97_explanations/section_97ex16_h3k36me2_context.R"
Rscript "$replay/97_explanations/section_97ex17_published_targets.R"
Rscript "$replay/97_explanations/section_97ex18_illustrative_marginals.R"
Rscript "$replay/97_explanations/section_97ex19_illustrative_interactions.R"
Rscript "$replay/97_explanations/historical/section_97ex20_old_summit_label.R"
Rscript "$replay/97_explanations/section_97ex21_center_figure.R"
# Compare all tabular bytes. PDF metadata includes the creation time,
# so compare rendered pixels after decoding both documents identically.
pdftoppm -scale-to 1300 -singlefile -png "$chapter/figures/centers.pdf" "$replay/current"
pdftoppm -scale-to 1300 -singlefile -png "$replay/$chapter/figures/centers.pdf" "$replay/second"
python3 -B - "$replay" <<'PY'
from pathlib import Path
import sys,hashlib,csv
root=Path('97_explanations')
run=Path(sys.argv[1])
files = sorted(f for folder in ('tables','figures','historical') for f in (root / folder).glob('*.tsv*'))
assert files==sorted(f.relative_to(run) for folder in ('tables','figures','historical') for f in (run/root/folder).glob('*.tsv*'))
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
rows=[(str(f),sha(f),sha(run/f)) for f in files]
rows.append(('centers.pdf pixels',sha(run/'current.png'),sha(run/'second.png')))
dst=Path('verification/rna/97ex_connected.tsv')
if dst.exists(): dst=dst.with_name("97ex_connected_"+run.name+".tsv")
with dst.open('x') as fh:
    out=csv.writer(fh,delimiter='\t',lineterminator='\n')
    out.writerow(['product','original_R_sha256','isolated_R_sha256','identical'])
    for f,a,b in rows:out.writerow([f,a,b,a==b])
assert all(a==b for _,a,b in rows)
print(len(files),'tabular products and all plot pixels agree')
PY
