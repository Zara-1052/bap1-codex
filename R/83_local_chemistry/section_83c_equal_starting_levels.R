# 83_local_chemistry/section_83c_equal_starting_levels.R
# Is the spatial contrast explained by CpGs starting at different levels within a locus?
# Unit: observed bands of the same region with common mass in a control stratum.
# Inputs: 83a matched CpG contributions, 82d and e fixed region weights and 82g effects.
# Outputs: 83_local_chemistry/tables/{cg_pair_profiles.rds,dynamic_range.tsv}
# Working directory: research/R
# Rscript 83_local_chemistry/section_83c_equal_starting_levels.R

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
})
source("83_local_chemistry/local_effects.R")
dir.create(chemistry_tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
w <- single_pair_design()
r <- read_panel_map()
dyads <- bind_rows(lapply(autosomes,function(chr) readRDS(file.path(paired_chromosomes,paste0(chr,".rds")))))
reference <- data.table::fread(file.path(match_tables,"effects.tsv.gz"),data.table=FALSE)

# 1. The earlier matched windows used both suffixes at P12. Here the
# additional local adjustment always uses the P12 half corresponding
# to adult calibration. Only adult responses enter this second test.
weights <- list()
for (sex in 0:1) for (fold in 0:1) {
  chosen <- w[w$sex==sex & w$mark_fold==fold, ]
  weights[[paste(sex,fold)]] <- block_weights(chosen,r)
}
rows_for <- function(pair,fold,rule) {
  d <- dyads[dyads$pair==pair & dyads$fold==fold & dyads$strata==rule, ]
  stopifnot(nrow(d)==nrow(r),!anyDuplicated(d$row))
  d[match(r$row,d$row), ]
}
x <- rows_for("core_mid",0,"adult")
unrestricted <- rows_for("core_mid",0,"all")
print(table(unrestricted$mass>0,x$mass>0))
print(head(x[x$mass>0,c("row","mass","C0x","C0y","T0x","T0y")]))

# 2. In each rule discard unsupported regions from *both* estimates.
# This separates the change in CpG weights from selecting other loci.
# Report the retained mass and effective common CpG contribution.
profiles <- list()
for (pair in names(band_pairs)) for (fold in 0:1) {
  original <- rows_for(pair,fold,"all")
  for (rule in c("all","adult","both","typed")) {
    matched <- rows_for(pair,fold,rule)
    for (sex in 0:1) {
      key <- paste(pair,fold,rule,sex)
      profiles[[key]] <- compare_pair(matched,original,weights[[paste(sex,fold)]],sex,pair,rule)
    }
  }
}
individual <- bind_rows(profiles)
results <- band_contrasts_table(individual,c("pair","strata"))
saveRDS(individual,file.path(chemistry_tables,"cg_pair_profiles.rds"))
write_precise(results,file.path(chemistry_tables,"dynamic_range.tsv"))

# 3. Before stratification, all sites within a band receive equal
# influence. Recover the 82g point estimates despite their intermediate
# single-precision storage at the regional measurement step.
first <- results %>% filter(strata=="all") %>%
    mutate(zone=sub("_","_minus_",pair,fixed=TRUE)) %>% rename(comparison=contrast)
earlier <- reference %>% filter(outcome=="adult_T") %>%
    select(mask,spec,model,comparison,zone,effect)
linked <- left_join(first,earlier,by=c("mask","spec","model","comparison","zone"),relationship="one-to-one")
stopifnot(max(abs(linked$matched_change-linked$effect))<1e-6)
print(results %>% filter(pair=="core_mid",mask=="main",contrast %in% c("U_vs_neither","A_vs_neither")) %>%
      select(contrast,strata,original_change,matched_change,matched_lower,matched_upper))
cat(nrow(results),"within-locus matched comparisons in",chemistry_tables,"\n")
