# From research/R    Rscript verification/rna/check_65gs05_07.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
checks <- list()
checks$nf <- check_gst(old_scale,"percentile_factors.tsv",read_scale("percentile_factors.tsv"),"track")
checks$totals <- check_gst(old_scale,"track_totals.tsv",read_scale("track_totals.tsv"),c("kind","track"))
checks$offsets <- check_gst(old_scale,"track_offsets.tsv",read_scale("track_offsets.tsv"),c("stage","batch","kind"))
checks$group <- check_gst(old_scale,"percentile_groupings.tsv",read_scale("percentile_groupings.tsv"),
                           c("grouping","group","kind","track"))
checks$factor <- check_gst(old_scale,"size_factors.tsv",read_scale("size_factors.tsv"),"track")
d <- read_scale("size_factor_offsets.tsv")
checks$factor_offsets <- check_gst(old_scale,"size_factor_offsets.tsv",
  subset(d,!scale %in% c("sf_outside","sf_percentile_full","frip_distinct")),c("stage","batch","scale"))
finish_gst(checks,"s05_07")
