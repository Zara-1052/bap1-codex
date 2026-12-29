# From research/R after replay_67_redteam.py   Rscript verification/rna/check_67r34.R
source("verification/rna/check_table.R")
source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
out <- "67_snp_blocks/redteam"
archive <- "../reviews/opus_redteam/results"
reference <- "verification/rna/iterations/67_redteam"
checks <- list()
for (name in c("haplotype_blocks_by_library.tsv","haplotype_oe_by_library.tsv.gz",
               "claim3_mismatch_by_mb.tsv.gz","claim3_extreme_bins_cross_mark.tsv",
               "claim3_mb_table.tsv.gz")) {
  d <- read_review(file.path(out,name))
  expected <- read_review(file.path(archive,name))
  digits <- if (name %in% c("haplotype_blocks_by_library.tsv","claim3_mismatch_by_mb.tsv.gz")) 1e-12 else 0
  checks[[name]] <- compare_sheet(d,expected,name,atol=digits,rtol=digits)
}
for (name in c("mismatch_unrounded","band_support","quiet_masked","unexcluded",
               "other_maps","background","all_depth")) {
  d <- if (name=="mismatch_unrounded") readRDS(file.path(out,"mismatch_ratios.rds")) else
      read_review(file.path(out,paste0(name,".tsv.gz")))
  checks[[name]] <- compare_sheet(d,read_review(file.path(reference,paste0(name,".tsv.gz"))),name)
}
# The original groups over already supported rows. Test whether two
# observed records separated by absent Mb windows entered the same run.
x <- read_review(file.path(out,"haplotype_blocks_by_library.tsv"))
y <- read_review(file.path(out,"haplotype_consecutive.tsv"))
stopifnot(all(y$end_mb-y$start_mb==y$n_mb))
id <- c("lib","chrom","start_mb","end_mb","n_mb")
ordered <- function(x) do.call(paste,x[id])
changed <- rbind(data.frame(policy="original",x[!ordered(x) %in% ordered(y),]),
                 data.frame(policy="consecutive",y[!ordered(y) %in% ordered(x),]))
print(changed)
write_precise(changed,"verification/rna/67r3_gaps.tsv")
write_checks(do.call(rbind,checks),"verification/rna/67r34.tsv")
