# 92_provenance/overlay_paths.R
# The original 22 and 25 sections retain their ordinary input and output
# locations. Set BAP1_PEAK_START=workbook only after 92o3–o3c to isolate
# the one-based DiffBind start correction. The label definitions in 22a
# still describe the historical grid and never read the corrected files.
source("23_peak_coordinates/full_peak_definition.R")
assay_root <- if (workbook_start) file.path(overlay_root,"assays") else "25_assays/tables"
ub_figures <- if (workbook_start) "92_provenance/figures/ubiquitin" else "22_ubiquitin/figures"
assay_figures <- if (workbook_start) "92_provenance/figures/assays" else "25_assays/figures"
