# 29_position/section_29ps06b_historical_signs.R
# How sensitive are comparisons with zero to the historical logistic solver?
# Unit    a measurement per gene and collection under the earlier orientation fit
# Inputs  29c15 counts, 29ps03 gene and block nominations, 29ps04 measured shares, astra original GLM solver
# Outputs 29_position/tables/ independently regenerated historical split masses and per-gene responses
# From research/R in mariner_env run
# Rscript 29_position/section_29ps06b_historical_signs.R

library(data.table)
setDTthreads(1L)
source("29_position/earlier_weights.R")
out <- position_root
data <- position_data("initial")
pairs <- readRDS(paste0(pair_prefix("initial"),"positions.rds"))
panel <- readRDS(paste0(pair_prefix("initial"),"measured.rds"))
plan <- pair_settings("initial")$grid[rule=="sequence"]

# 29ps06b.1  Preserve the earlier numerical calculation separately ----
# Refit the same probability model on each R-selected block
# pair. Both stages use the same physical sequence-only designs.
masses <- list()
for (i in 1:36) {
  choice <- nominate_blocks(data,"internal","k36",i)
  set <- compact_pair(data,choice)
  design <- matching_columns(set,plan,character())
  w <- earlier_fit(design,set$pair)
  selected <- pairs[split==i-1L]
  stopifnot(all(data$blocks$block[choice$pair$h]==selected$high),
            all(data$blocks$block[choice$pair$l]==selected$low),
            max(abs(w-selected$sequence_none_raw))<1e-10)
  masses[[i]] <- cbind(selected[,.(gene,split,high,low,sequence_none_raw)],prior_mass=w)
}
weights <- rbindlist(masses)
stopifnot(identical(weights$gene,pairs$gene))
cat("Largest difference from independent weight",max(abs(weights$prior_mass-weights$sequence_none_raw)),"\n")
write_precise(weights,file.path(out,"historical_pair_mass.tsv.gz"))

# 29ps06b.2  Carry the recovered weights through the strict sign calculation ----
# Sum the same split contributions in rotation order. The
# denominator is common to all samples of a gene. Treatment
# differences exactly equal to zero get no directional flag.
genes <- copy(panel$genes)
for (mark in c("early","adult","me1","ac")) {
  sample <- panel$metadata[[mark]]
  fit <- per_gene(panel$assays[[mark]],weights$prior_mass/36,panel$index)
  y <- fit$level
  if (mark=="early") genes[,weight:=fit$mass]
  genes[,(mark):=group_change(y)]
  days <- split(seq_len(nrow(sample)),as.character(sample$collection))
  for (day in names(days))
    genes[,(paste0(mark,"_",day)):=group_change(y[,days[[day]],drop=FALSE])]
}
print(genes[abs(`adult_2024-01-03`)<1e-10 & `adult_2024-01-03`!=0,
            .(id,name,adult,`adult_2024-01-03`)])
write_precise(genes,file.path(out,"historical_gene_directions.tsv.gz"))
cat("Saved the earlier numerical path in",out,"\n")
