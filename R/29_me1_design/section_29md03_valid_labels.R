# 29_me1_design/section_29md03_valid_labels.R
# Would alternative genotypes balanced for sex and collection give comparable numbers of calls?
# Unit    one of the 24 admissible labelings and one normalization method
# Inputs  29md01 coding counts and assignments, 29md02 actual model calls
# Outputs 29_me1_design/tables/ me1_labels_depth.tsv and me1_labels_TMM.tsv
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md03_valid_labels.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("29_me1_design/collection_models.R")
out <- me1_root
panel <- me1_input("coding")
labels <- panel$labels
actual <- fread(file.path(out,"me1_coding_designs.tsv"),dec=".")
columns <- panel$meta$key

# 29md03.1  Refit the complete model for every possible labeling ----
# Keep the physical samples and the covariates fixed, including
# TMM depths. The label reversal provides an internal check on
# the direction of the coefficient and the number of calls.
for (scale_name in scales) {
  set.seed(871443L)
  results <- list()
  for (i in seq_len(nrow(labels))) {
    s <- copy(panel$meta)
    assigned <- as.integer(unlist(labels[i,..columns]))
    s[,group:=assigned]
    fit <- contrast_fit(panel$counts,s,"coding",scale_name,"main",paste0("allocation",i),strong=FALSE)
    results[[i]] <- cbind(fit$summary,assignment=i,original=labels$original[i],
                       true_mutants=sum(s$group*panel$meta$group))
  }
  table <- rbindlist(results)
  original <- table[original==TRUE]
  reversed <- table[true_mutants==0L]
  stopifnot(original$n_sig==actual[model==paste0("coding_",scale_name,"_main"),n_sig],
      original$gain==reversed$loss,original$loss==reversed$gain)
  print(table[order(-n_sig),.(assignment,original,true_mutants,n_sig,gain,loss)][1:5])
  write_precise(table,file.path(out,paste0("me1_labels_",scale_name,".tsv")))
}
cat("Saved exact label comparisons in",out,"\n")
