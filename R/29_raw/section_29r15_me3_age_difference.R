# 29_raw/section_29r15_me3_age_difference.R
# Where is the H3K27me3 genotype contrast stronger in adults than at P12?
# Unit    an active summit with sufficient counts at both ages, tested in one joint model
# Inputs  29r11 counts at both ages and 29r12 text-scale exposure estimates
# Outputs 29_raw/tables/precision/ adult-minus-P12 interaction, test families, diagnostics and exact inputs
# From research/R in mariner_env run
# Rscript 29_raw/section_29r15_me3_age_difference.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("29_raw/me3_change.R")
out <- raw_space
early <- age_samples("early")
adult <- age_samples("adult")
s <- rbind(early,adult)
scales <- c("depth","tmm","historical")
set.seed(343719L)

# 29r15.1  Compare genotype differences across collections and ages ----
# Five collection-date columns identify five distinct starting levels.
# Adjust separately for the one male P12 pair. The extraAdult term
# is the adult effect minus the P12 effect, in log2 count units.
design <- me3_design(s,"interaction")
print(design)
offsets <- do.call(rbind,lapply(age_sets,function(age)
    read.delim(file.path(out,paste0("raw_",age,"_normalization.tsv")),check.names=FALSE)))

# 29r15.2  Protect both ages from a nearly empty comparison ----
# The full BH family contains the original 9,132 active windows.
# The interaction filter uses 15 pooled counts at each age, applied
# in me3_change after ensuring the intervals align exactly.
models <- list()
for (mode in count_modes) {
  a <- me3_counts("early",mode,"active",early)$counts
  b <- me3_counts("adult",mode,"active",adult)$counts
  stopifnot(identical(rownames(a),rownames(b)))
  exposures <- offsets[offsets$mode==mode,]
  stopifnot(identical(exposures$key,s$key))
  print(table(early=rowSums(a)>=15L,adult=rowSums(b)>=15L))
  for (scale in scales) {
    fit <- me3_change(cbind(a,b),s,exposures[[scale]],"interaction","pooled",
                      "adult_minus_P12",mode,"active",scale)
    print(fit$qc[,.(mode,scale,n,n_total,gain,loss,gain2,loss2)])
    models[[length(models)+1L]] <- fit
  }
}
save_changes(models,"raw_interaction")
cat("Saved joint age models under",out,"\n")
