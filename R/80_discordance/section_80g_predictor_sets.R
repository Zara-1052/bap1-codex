# 80_discordance/section_80g_predictor_sets.R
# What can chromatin changes add after adjusting for compartment and RNA?
# Unit: one eligible 25 kb bin, with its chromosome held out as a block.
# Inputs: 80f regional.rds and, for source precision, the 80e ordered version.
# Outputs: 80_discordance/tables/{model_terms.tsv,design_raw.rds,design_rank.rds,
# cohorts.tsv.gz,normalization_examples.tsv,model_support.tsv}
# Working directory: research/R
# Rscript 80_discordance/section_80g_predictor_sets.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/regional_design.R")
source("shared/precision.R")
out <- discord_tables
arithmetic <- Sys.getenv("BAP1_PREDICTOR_LOG","source")
t <- model_input(arithmetic)
data.table::setDTthreads(1L)

# 1. Start with total modified CG and compare two models. Both
# include the two ubiquitin levels, from both genotypes. Only the
# second uses the corresponding changes at P12 and in adulthood.
raw <- predictor_families(names(t),"raw")
example <- nested_sets(raw)
print(example$models$no_histone_U)
print(setdiff(example$models$all,example$models$no_histone_U))
cat(nrow(t),"eligible 25 kb bins\n")

# 2. List every included variable for each nested comparison.
# The two modes differ only where both raw counts and rank profiles
# exist. A separate set of comparisons includes the measured CAC
# change as a predictor only when it cannot also be the outcome.
terms <- list()
for (mode in c("raw","rank")) {
  d <- nested_sets(predictor_families(names(t),mode))
  requested <- d$comparisons
  stopifnot(!anyDuplicated(requested$model))
  flatten <- function(name) paste(d$models[[name]],collapse=",")
  terms[[mode]] <- data.frame(mode,requested,X0=vapply(requested$base,flatten,""),
            X1=vapply(requested$full,flatten,""),row.names=NULL)
  saveRDS(d,file.path(out,paste0("design_",mode,".rds")))
}
write_precise(bind_rows(terms),file.path(out,"model_terms.tsv"))

# 3. Preserve memberships before fitting. The 'local' comparison
# needs 20 occupied bins per megabase, 'within100' needs three
# per 100 kb. Both use centered measurements and outcomes.
fields <- example$models$all
members <- t[c("chrom","start","end")]
members$tree_fold <- (t$chr_n-1L)%%5L
support <- list()
for (name in region_studies) {
  data <- region_cohort(t,name,fields,regional_targets[1:4])
  selected <- paste(data$chrom,data$start)
  members[[name]] <- paste(members$chrom,members$start) %in% selected
  support[[name]] <- data.frame(cohort=name,n=nrow(data),chromosomes=n_distinct(data$chrom))
  if (name=="local") {
    ids <- which(members$local)
    first <- data$chrom==data$chrom[1] & data$mb==data$mb[1]
    tab <- data.frame(data[first,c("chrom","start","mb")],
        total_before=t$adult_T[ids[first]],total_local=data$adult_T[first],
        ub_before=t$adult_ub_raw[ids[first]],ub_local=data$adult_ub_raw[first])
    print(head(tab))
    write_precise(tab,file.path(out,"normalization_examples.tsv"))
  }
}
print(bind_rows(support))
write_precise(members,file.path(out,"cohorts.tsv.gz"))
write_precise(bind_rows(support),file.path(out,"model_support.tsv"))
cat("Saved both predictor sets and all study populations in",out,"\n")
