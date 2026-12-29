# 24_offsets/reported_annotations.R
# Verbatim category names from the original summary. These are reported
# annotations attached after measuring the tracks, not inferred labels.
# Their numerical claims are checked separately in check_24vw.R.
joint_membership <- c(adult_gst_250724="gst_adult_all16",adult_gst_250917="gst_adult_all16",
    adult_gst_260404="gst_adult_all16",adult_ctcf="ctcf_NEB + ctcf_PCI (one run per preparation pair)")
reported_labels <- c(
    adult_atac="not applied: RPKM-like values (integer multiples), p99 unequal",
    P12_k4="not applied: RPKM-like values; two control reference tracks only",
    gst_260404_all6="alternative membership tested and rejected (P12 7.44 vs adult 9.58)",
    proxy_k36me3="mean of the 6 rnorm replicates per genotype (0.01/6 grid; totals equal to 1e-6, code/proxy_totals.py)",
    proxy_mecp2="mean of the 8 ctrl / 8 mut adult GST tracks of the 16-track run, incl. the 260404 pair (0.01/8 grid; totals equal to 1e-6, code/proxy_totals.py)",
    proxy_ub="byte-identical to adult H2AK119ub Ctrl4 (2024-07-25) and Mut2 (2024-01-03) of the 12-track run; cross-date pair",
    proxy_ac="ctrl byte-identical to adult H3K27ac Ctrl1; mut = Mut1 x 0.9724 (another 2-dp run); both 2024-01-03",
    proxy_z="H2A.Z late ctrl_1 x 1.2474 and mut_1 x 1.2137 (2-dp grid; another run)",
    proxy_atac="ATACctrl2 x 0.5986 and ATACmut2 x 0.6209 (2-dp grid: a percentile run the plotted ATAC tracks did not get)",
    proxy_me3="mut = plotted H3K27me3mut2 x 0.9832; ctrl matches no plotted replicate (r <= 0.82)",
    proxy_k27me1="the manifest adult_k27me1 pair (same files); 2-dp grid, run unidentified",
    proxy_k4="the manifest adult_k4 pair (same files); ctrl = /media/rs_256/pearson_corr/H3K4me3230927ctrlRnormTogether.bw")

reported_rule <- function(id,same,on_grid,n) {
  if (id %in% names(reported_labels)) return(unname(reported_labels[id]))
  if (id %in% names(joint_membership)) {
    qualifier <- if (same) "" else " (p99 unequal on this subset)"
    return(paste0("applied in joint run: ",joint_membership[id],qualifier))
  }
  if (same && on_grid && n>1L) return("applied: identical p99 within run")
  if (on_grid && !same) return("rnorm output (0.01 grid) of an unidentified run; p99 unequal on this pair")
  "indeterminate"
}

