# 69_granule_dna/section_69gd11_technical_filters.R
# Do the same age contrasts depend on a mate, lane or duplicate choice?
# Unit    A laboratory target measured under one technical restriction.
# Inputs  69gd05 panels, 69gd06 orientation scores, 69gd10 primary estimates.
# Outputs 69_granule_dna/tables/{first_three,first_six,all}/<mode>*.tsv.gz,
#         <mode>_deletions.rds and technical_comparison.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd11_technical_filters.R

source("69_granule_dna/age_contrasts.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
sites <- readRDS(file.path(out,"sites.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
technical <- c("r1","r2","lane1","lane2","earliest","latest","high_quality","long","short","last_copy")
phases <- c("first_three","first_six","all")

# 1. The count restrictions were applied before deduplication in 69gd05.
# Check the two mates and lanes separately, the first and last two cycle
# windows, Q30, insert length 250–600 or <250 bp and the last copy.
# These comparisons allow support to change. See 69_age_transfer for
# the stricter test on identical CpGs across mates or lanes.
print(chemistry_comparisons("first_three","r1"))
print(chemistry_comparisons("all","r1"))
support <- read.delim(file.path(out,"support_all.tsv"))
print(aggregate(cbind(selected_raw,unique_calls,paired)~rule,
                subset(support,stage=="P7" & chem=="BS"),sum))

# 2. For a given filter, measure all seven score-model terms before
# comparing the oriented subsets. Preserve missing tests at low depth.
run_filter <- function(phase,mode) {
  measure <- granule_rates(read_granule_counts(panels,phase,mode))
  results <- granule_comparison(sites,measure,phase,mode)
  save_granule_comparison(results,phase,mode,out)
  results$summary
}

# 3. Pull the same two primary contrasts from each calculation. The
# sites and four screen estimates are in the adjacent coverage and
# screen tables. None of these variants increases the number of mice.
comparisons <- list()
for (phase in phases) {
  main <- read.delim(file.path(out,phase,"main.tsv.gz"))
  results <- parallel::mclapply(technical,function(mode) run_filter(phase,mode),
                                mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(results,is.data.frame,TRUE))
  if (length(bad)) stop(phase," ",technical[bad[1]]," ",results[[bad[1]]])
  whole <- do.call(rbind,c(list(main),results))
  rows <- subset(whole,coverage=="paired1" & assay=="T" & stage=="change" &
                 group %in% c("gain","loss","gain_minus_loss") &
                 ((method=="aligned" & endpoint=="gap") | (method=="score" & endpoint=="A")))
  comparisons[[phase]] <- data.frame(phase,rows)
  print(rows[rows$group=="gain_minus_loss",c("mode","method","value","lo","hi")])
}
sensitivity <- do.call(rbind,comparisons)
write_precise(sensitivity,file.path(out,"technical_comparison.tsv"))
cat("Saved all technical comparisons and",nrow(sensitivity),"primary estimates under",out,"\n")
