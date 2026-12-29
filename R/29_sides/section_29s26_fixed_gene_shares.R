# 29_sides/section_29s26_fixed_gene_shares.R
# Does a fragment prior matter when high- and low-response internal gene blocks carry fixed weights?
# Unit    one of 1,451 genes with distinct 25 kb high- and low-response block assignments
# Inputs  29c15 initial block profiles and 29c17 sequence-balanced weights, 29s25 fixed-share estimator
# Outputs 29_sides/tables/ within_contribution_fixed.tsv, fixed gene masses and gene library fractions
# From research/R in mariner_env run
# Rscript 29_sides/section_29s26_fixed_gene_shares.R

library(data.table)
setDTthreads(1L)
source("29_sides/position_shares.R")
out <- side_root
data <- readRDS("29_coding/tables/profiles_initial_map30.rds")
d <- data$blocks
w <- block_assignments(d,orientation_weights("initial"))
groups <- gene_terms(d,w)
q <- groups$genes
write_precise(q,file.path(out,"fixed_gene_mass.tsv"))

# 29s26.1  Restore a common 25 kb exposure for each block ----
# Measured blocks can have less than 25 kb of unmasked sequence.
# Use their measured rate to calculate an equivalent count at full
# width before adding the half- and two-fragment priors.
arms <- libraries <- list()
for (age in age_names) {
  meta <- data$samples[[age]]
  y <- data$signal[[age]]
  stopifnot(identical(colnames(y),meta$key))
  raw <- sweep(y,2L,meta$map30,"*")*25000/1e9
  arms[[age]] <- gene_arms(raw,w,groups$sum_by)
  print(arms[[age]][1L,,])

  # 29s26.2  Obtain the displayed sample fractions separately on the rate scale ----
  # The gene weights stay the same across libraries. An empty pair
  # of arms carries a share of one half in the displayed comparison.
  rates <- gene_arms(y,w,groups$sum_by)
  total <- rates[,1L,]+rates[,2L,]
  high <- rates[,1L,]/total
  high[total==0] <- .5
  share <- 100*colSums(high*q$mass)/sum(q$mass)
  libraries[[age]] <- cbind(meta[,.(sample=key,collection=as.character(collection),condition)],
                   measure=share,age=age,region="gene",n=nrow(q))
}
fixed <- fixed_shares(q,arms,data$samples[age_names])
print(fixed[,.(age,method,n,estimate,low,high,chr_low,chr_high)])
write_precise(fixed,file.path(out,"within_contribution_fixed.tsv"))
write_precise(rbindlist(libraries),file.path(out,"gene_high_side_samples.tsv"))
cat("Saved fixed shares for",nrow(q),"genes in",out,"\n")
