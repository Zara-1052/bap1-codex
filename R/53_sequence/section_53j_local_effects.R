# 53_sequence/section_53j_local_effects.R
# Which local sequence associations change with genotype or normal development?
# Unit: a slope per reference SD within windows or matched cells, measured in a pool.
# Inputs: 53h and 53i weighted cross-products, 01a library order.
# Outputs: 53_sequence/tables/{lab,sensitivity,match,selection}_*.tsv*, variance inflation
# and predictor correlations, and lab_coefficients.rds for direct comparisons.
# Working directory: research/R
# Rscript 53_sequence/section_53j_local_effects.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_effects.R")
tables <- "53_sequence/tables"
pools <- dna_pools()
data.table::setDTthreads(1L)
lab <- read_moment_panel("lab")

# 1. Combine chromosomes before fitting. The within-window design
# is common to all pools for this group. Strong correlation between
# substrate measures makes individual conditional coefficients unstable.
whole <- omit_chromosomes(lab,lab$sets[["lab primary all all"]])
m <- whole$matrices[["00"]]$full
xx <- m[1:9,1:9]
correlation <- xx/sqrt(outer(diag(xx),diag(xx),"*"))
print(round(correlation,3))
vifs <- lapply(names(model_terms),function(model) {
  variables <- model_terms[[model]]
  shared <- correlation[variables,variables]
  data.frame(model,feature=variables,vif=diag(solve(shared)),row.names=NULL)
})
variance <- bind_rows(vifs)
print(filter(variance,vif>10))
write_precise(data.frame(feature=predictors,correlation,row.names=NULL),file.path(tables,"within_correlations.tsv"))
write_precise(variance,file.path(tables,"variance_inflation.tsv"))

# 2. Inspect the common model for 5hmCG across four control pools,
# then all four paired adult differences and their conditional interval.
slopes <- fit_moments(m)
print(slopes[grep("^common",rownames(slopes)),paste0("H",8:11)])
example <- report_lab(whole$prefix,coefficient_array(whole),pools)
print(example$effects %>% filter(model=="common",effect=="adult",outcome=="H") %>%
   select(feature,value,lo,hi,pool_lo,pool_hi,F1,F2,M1,M2))

# 3. Repeat across supports. Every split uses its held-out controls.
# The pace test asks whether one factor multiplying the control change
# could explain the mutant change for both levels and site preferences.
primary <- analyze_panel(lab,pools,retain=TRUE)
save_estimates(primary,"lab")
saveRDS(primary$fitted,file.path(tables,"lab_coefficients.rds"))
for (stage in c("sensitivity","match","selection")) {
  input <- read_moment_panel(stage)
  results <- analyze_panel(input,pools,short=stage=="sensitivity")
  save_estimates(results,stage)
  print(results$unsupported)
  print(results$effects %>% filter(group=="gain_both",model=="common",feature=="TM",
                       effect=="adult",outcome=="H") %>% select(version,spec,value,lo,hi,cells_min) %>% head(16))
}
cat("Saved sequence fits, omissions summaries and pool comparisons in",tables,"\n")
