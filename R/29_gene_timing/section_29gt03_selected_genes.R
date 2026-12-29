# 29_gene_timing/section_29gt03_selected_genes.R
# Do adult H3K36me2 differences persist after matching gene length and summit position?
# Unit    one gene in a selected quarter of one of the 36 sex-balanced animal splits
# Inputs  29gt02 modeled genes, 29l0 individual H3K36 pairs and 29h02 covariate definitions
# Outputs 29_gene_timing/tables/ timing_gene_weights, timing_gene_splits and exact split memberships
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt03_selected_genes.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/timing_weights.R")
out <- gene_root
input <- gene_age_input()
d <- input$sites
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29gt03.1  Contrast RNA-eligible genes with the more restricted normal panel ----
# Include all modeled genes in the second test. The primary one
# requires a joint mean of 100. The normal test also requires all
# three developmental expression values and balances each of them.
eligible <- d$baseMean>=100
populations <- list(expressed=eligible,all=rep(TRUE,nrow(d)),
          normal=eligible & complete.cases(d[,..trap_groups]))
print(vapply(populations,sum,0))
example <- d[eligible]
panels <- k36_panels(example,six=TRUE)
one <- gene_rotation(example,panels,"expressed",character(),1L)
print(one$support)
print(head(one$membership$landmark))

# 29gt03.2  Average weights across supported rotations ----
# A gene in the middle of the distribution gets zero weight for
# that split. The next split can place it in either outer quarter.
fits <- memberships <- list()
for (name in names(populations)) {
  use <- populations[[name]]
  x <- d[use]
  fit <- gene_assignment(x,name,workers=workers)
  cat(name,nrow(fit$support),"supported fits, mean held-out response",mean(fit$support$held),"\n")
  memberships[[name]] <- cbind(x[,.(landmark,id10,id25)],
                              w_high=fit$weights[,1L],w_low=fit$weights[,2L])
  fits[[name]] <- fit
}
weights <- rbindlist(memberships,idcol="contrast")
write_precise(weights,file.path(out,"timing_gene_weights.tsv.gz"))
write_precise(rbindlist(lapply(fits,"[[","support")),file.path(out,"timing_gene_splits.tsv"))
write_precise(rbindlist(lapply(fits,"[[","errors")),file.path(out,"timing_gene_failures.tsv"))
saveRDS(lapply(fits,"[[","membership"),file.path(out,"timing_gene_assignments.rds"))
cat("Saved",nrow(weights),"pooled gene assignments in",out,"\n")
