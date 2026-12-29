# From research/R in mariner_env   Rscript verification/rna/check_62g2.R
source("verification/rna/mixture_tables.R")
d <- read62("coverage_limits.tsv")
original <- read62("allowed_variation.tsv")
for (n in c(7,12)) {
  row <- subset(d,classes==n & case=="all" & rule=="complete")
  stopifnot(abs(mean(row$gap)-original$avg_gap[original$spec==paste0("shared",n)])<1e-8)
}
boundary <- compare_sheet(read62("coverage_profiles_model.tsv.gz"),read62("coverage_profiles.tsv.gz",reference62),
                          "coverage model inputs",atol=0,rtol=0)
write_checks(rbind(check62("coverage_limits.tsv"),check62("coverage_profiles.tsv.gz"),boundary),
             "verification/rna/62g2.tsv")
