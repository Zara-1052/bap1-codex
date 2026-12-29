# 46_ring_dna/historical/section_46q2_initial_solver.R
# Did the first numerical solver reach the intended precision?
# Unit: a summit, starting with joint gains in the RING1B panel.
# Inputs: 46k properties and 46q specification.
# Output: 46_ring_dna/historical/initial_solver.tsv
# Working directory: research/R
# Rscript 46_ring_dna/historical/section_46q2_initial_solver.R
# Historical failure only. Continue with 46q for estimates.

source("46_ring_dna/balance_terms.R")
source("shared/precision.R")
sites <- readRDS("46_ring_dna/tables/properties.rds")
output <- "46_ring_dna/historical/initial_solver.tsv"

# 1. The first run omitted its Cartesian-product import and never selected
# sites. With that import present, the first specification used the first
# half of the controls to balance groups defined by adult acetylation.
group <- matching_population(sites,"ring","activity")
joint <- sites[group$index, ]
design <- balance_variables(joint,"activity",1L)
print(table(group$case))
result <- list()
for (model in balance_models[-1]) {
  fit <- fit_overlap(design$values[design$sets[[model]]],group$case,limited_memory=TRUE)
  result[[model]] <- data.frame(panel="ring",comparison="activity",select=1L,model,
                                as.data.frame(fit$solver))
  print(result[[model]])
  if (!fit$solver$success) break
}
diagnoses <- do.call(rbind,result)
write_precise(diagnoses,output)
cat("First attempted solver path saved at",output,"\n")
