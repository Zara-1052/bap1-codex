# From research/R in mariner_env after replay_62_draws.py   Rscript verification/rna/check_62d.R
source("verification/rna/mixture_tables.R")
original <- read_npz("verification/rna/62_draws.npz")$critique
draws <- read62("draws.rds")
stopifnot(identical(dim(original),dim(draws)),all(original==draws))
cat(nrow(draws)-1L,"resampled chromosomes and the full set, all assignments identical\n")
files <- c("ranks.tsv.gz","chromosome_sums.tsv.gz","split_results.tsv","bounds.tsv")
checks <- lapply(files,check62)
checks$rounded <- compare_sheet(read62("chromosome_sums_model.tsv.gz"),read62("chromosome_sums.tsv.gz",reference62),
                                "chromosome sums model boundary",atol=0,rtol=0)
report <- read62("bounds.tsv")
pilot <- subset(read62("mature_pilot.tsv",prior62),mode=="shared_pilot" & term=="WGBS")
for (pair in 1:2) {
  d <- subset(report,assay=="WGBS" & batch==pair & pct==100)
  first <- d$value[match(c("delta_A","delta_B"),d$term)]
  q <- pilot[pilot$pair==pair,]
  second <- q$estimate[match(c("K4_RING","ac_loss"),q$group)]
  stopifnot(max(abs(first-second))<1e-7)
  print(data.frame(pair=pair,critique=first,prior=second,delta=first-second))
}
write_checks(do.call(rbind,checks),"verification/rna/62d.tsv")
