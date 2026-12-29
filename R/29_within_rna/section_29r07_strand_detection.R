# 29_within_rna/section_29r07_strand_detection.R
# Is apparent opposite-strand detection a consequence of library depth?
# Unit    Detection probability or transformed count per block and RNA library.
# Inputs  29r03 raw counts and validation, 29c15 measured chromatin positions.
# Outputs 29_within_rna/tables/within_rna_leakage.tsv, detection_inputs.rds
#         and detection_examples.tsv with all readouts for one gene.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r07_strand_detection.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
source("29_within_rna/detection_probabilities.R")
out <- "29_within_rna/tables"
d <- readRDS("29_coding/tables/profiles_initial_map30.rds")$blocks
rna <- rna_input(d,out)
n <- copy(rna$validation)
example_gene <- "Xkr4"

# 29r07.1  Keep separate denominators for the two depth policies ----
# Standardize by mapped alignment records or by pairs assigned to
# the original unsplit intron annotation. A smaller library determines
# the target depth under each policy. All retention probabilities are
# expectations, so the analysis needs no thinning seed.
combined <- rna$measurements$sense+rna$measurements$opposite
n[,opposite_fraction:=colSums(rna$measurements$opposite)/colSums(combined)]
n[,mapped_fraction:=min(mapped)/mapped]
n[,old_assigned_fraction:=min(old_assigned)/old_assigned]
print(n[,.(sample,opposite_fraction,mapped_fraction,old_assigned_fraction)])
write_precise(n,file.path(out,"within_rna_leakage.tsv"))

# 29r07.2  Compare observed and expected detection in one library ----
# If a block has k fragments of the orientation of interest, the
# probability of one or more retained pairs is 1-(1-p)^k. Use a
# binomial upper tail to include thresholds of two and five as well.
k <- rna$measurements$opposite[,1L]
p <- n$old_assigned_fraction[1L]
expected <- 100*(1-(1-p)^k)
calculated <- detection_probability(rna$measurements$opposite,n$old_assigned_fraction,1L)
stopifnot(max(abs(expected-calculated[,1L]))<1e-10)

# 29r07.3  Test a spatially uniform opposite-strand probability ----
# Assign every observed pair in one library its overall probability
# of pointing opposite to the gene. This predicts a detection rate
# even at sites where a particular orientation was never observed.
# The final residual subtracts that expectation from observed detection.
measurements <- detection_metrics(rna,n)
use <- d$name==example_gene & d$internal & rna$blocks$intron_bp>=10000L
example <- cbind(rna$blocks[use,.(id,name,chrom,block,intron_bp)],
            sense=rna$measurements$sense[use,1L],opposite=k[use])
for (metric in names(measurements$opposite))
  example[,(metric):=measurements$opposite[[metric]][use,1L]]
print(example[,.(block,opposite,any,old_assigned_at_least_1,constant_fraction)])
write_precise(example,file.path(out,"detection_examples.tsv"))
saveRDS(measurements,file.path(out,"detection_inputs.rds"))
cat("Saved",sum(lengths(measurements)),"block measurements in",out,"\n")
