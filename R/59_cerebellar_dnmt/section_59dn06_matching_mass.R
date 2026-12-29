# 59_cerebellar_dnmt/section_59dn06_matching_mass.R
# How much weight can each stratum carry when every library must be represented?
# Unit: a GC and level bin, or a nonpalindromic pair of complementary words.
# Inputs: 59dn05 per-chromosome sums, 59dn01 biochemical scores.
# Outputs: 59_cerebellar_dnmt/tables/balanced_support.tsv, matching_weights.rds
# and matching_omissions.tsv.gz for all chromosome and screen choices.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn06_matching_mass.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/matched_samples.R")
scores <- dnmt_scores()
minimum_mass <- 30L
jobs <- balance_groups()
blocks <- lapply(autosomes,function(chr) read_strata(chr)$summaries)

# 1. Level matching in two groups uses the least common mass over
# eight cells per stratum. The four mice never share observations.
example <- match_screen(blocks,"level",c("gain","stable"),"11",scores,minimum_mass)
print(head(example$weights[[1]]))
print(example$coverage)
print(example$values[[1]])

# 2. An exact motif comparison matches all four libraries on both
# orientations. Look at a single pair of words before the full set.
pair <- match_screen(blocks,"motif","gain","11",scores,minimum_mass)
w <- pair$weights[[1]]
print(head(data.frame(first=scores$word[w$first],second=scores$word[w$second],mass_per_side=w$mass)))
print(pair$coverage)
print(pair$values[[1]])

# 3. Recreate the matching from the remaining chromosomes on each
# omission. A sparse subset may lose support before the whole set.
designs <- list()
coverage <- omissions <- list()
for (kind in names(jobs)) for (groups in jobs[[kind]]) {
  label <- paste(groups,collapse="_vs_")
  results <- list()
  for (screen in age_screens) {
    result <- match_screen(blocks,kind,groups,screen,scores,minimum_mass)
    i <- length(omissions)+1L
    if (!is.null(result$coverage)) coverage[[i]] <- result$coverage
    omissions[[i]] <- data.frame(method=kind,match=label,screen,omit=0:19,
          strata=vapply(result$weights,nrow,0L),mass_per_side=vapply(result$weights,function(x) sum(x$mass),0.))
    results[[screen]] <- result
  }
  designs[[paste(kind,label)]] <- list(kind=kind,groups=groups,screens=results)
  cat(kind,label,"rematched on all 19 omissions\n")
}
write_precise(bind_rows(coverage),file.path(dnmt_tables,"balanced_support.tsv"))
write_precise(bind_rows(omissions),file.path(dnmt_tables,"matching_omissions.tsv.gz"))
saveRDS(designs,file.path(dnmt_tables,"matching_weights.rds"))
cat(length(designs),"matching comparisons in",dnmt_tables,"\n")
