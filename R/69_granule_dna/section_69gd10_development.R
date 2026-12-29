# 69_granule_dna/section_69gd10_development.R
# How does inference change from an equal prefix to all sequenced pairs?
# Unit    A CpG in a specified screen and chemical comparison.
# Inputs  69gd05 panels and 69gd06 design, memberships and reference tracks.
# Outputs 69_granule_dna/tables/{first_three,first_six,all}/main*.tsv.gz
#         plus main_deletions.rds, retaining all 19 omissions and model inputs.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd10_development.R

source("69_granule_dna/age_contrasts.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
sites <- readRDS(file.path(out,"sites.rds"))
mode <- "main"
phases <- c("first_three","first_six","all")
data.table::setDTthreads(1L)

# 1. The first three disjoint blocks per lane gave a balanced 192M pairs.
# The complete study contains this prefix. The middle set here exercises
# a six-block option in the source with no archived comparison table.
print(chemistry_comparisons("first_three",mode))
print(chemistry_comparisons("all",mode))
summary_rows <- list()
for (phase in phases) {
  measure <- granule_rates(read_granule_counts(panels,phase,mode))
  results <- granule_comparison(sites,measure,phase,mode)
  save_granule_comparison(results,phase,mode,out)
  # At low depth a missing estimate can reflect too few sites after
  # one omission. Inspect the actual eligible and excluded groups.
  exclusions <- subset(results$coverage,lowest<minimum)
  cat(nrow(exclusions),"excluded screen comparisons\n")
  if (nrow(exclusions)) print(head(exclusions[setdiff(names(exclusions),"ordered_sha")]))
  summary_rows[[phase]] <- data.frame(phase,results$summary)
}

# 2. Compare identical definitions across stages. More reads can enlarge
# the common site set even at an unchanged depth threshold. A smaller
# genomic interval alone supplies no evidence of biological replication.
estimates <- do.call(rbind,summary_rows)
primary <- subset(estimates,group %in% c("gain","loss","gain_minus_loss") &
                   coverage=="paired1" & assay=="T" & stage=="change" &
                   ((method=="aligned" & endpoint=="gap") | (method=="score" & endpoint=="A")))
print(primary[c("phase","group","method","value","lo","hi")])
write_precise(primary,file.path(out,"depth_comparison.tsv"))
cat("Saved all screen-specific decisions and contrasts under",out,"\n")
