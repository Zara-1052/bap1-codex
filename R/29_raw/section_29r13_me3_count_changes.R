# 29_raw/section_29r13_me3_count_changes.R
# Which windows support an H3K27me3 change, and which support a greater than twofold change?
# Unit    a tested 4,001 bp active window or historical full-width interval in one age-specific model
# Inputs  29r10–12 counts, sample rosters and four normalization choices
# Outputs 29_raw/tables/precision/ per-age changes, FDR families, diagnostics, exact designs and exclusions
# From research/R in mariner_env run
# Rscript 29_raw/section_29r13_me3_count_changes.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("29_raw/me3_change.R")
out <- raw_space
ages <- strsplit(Sys.getenv("BAP1_ME3_AGE","early,adult"),",",fixed=TRUE)[[1L]]
stopifnot(all(ages %in% age_sets))
print(sessionInfo())

# 29r13.1  Examine the primary comparison before the alternatives ----
# The coefficient of conditionmut compares a mutant to control at
# the same collection date. The four libraries per condition have
# unequal depths. Each depth is the complete autosomal total.
first <- age_samples(ages[1L])
sample_matrix <- me3_design(first,"date")
example <- me3_counts(ages[1L],"map30","active",first)
print(sample_matrix)
print(example$counts[1:4,])
print(first[,c("key","collection_date","condition","map30")])

# 29r13.2  Retain the actual model family for each count definition ----
# Only P12 has both sexes. The distinct-endpoint sensitivity uses
# the pooled-count rule and collection date. The historical full
# intervals omit the disjoint reference offset.
model_options <- function(age,mode,population) {
  choices <- data.table(scale=c(rep("depth",5L),"tmm","historical","historical_disjoint"),
       model=c("date","unpaired","pair",rep("date",5L)),
       filter=c("pooled","pooled","pooled","strict","positive","pooled","pooled","pooled"))
  if (age=="early") choices <- rbind(choices,data.table(scale="depth",model="date_sex",filter="pooled"))
  if (mode=="unique") choices <- choices[model=="date" & filter=="pooled"]
  if (population=="historic")
    choices <- choices[model=="date" & filter=="pooled" & scale!="historical_disjoint"]
  choices
}
for (age in ages) {
  set.seed(343719L)
  s <- age_samples(age)
  calibration <- readRDS(file.path(out,paste0("raw_",age,"_calibration.rds")))
  fits <- list()
  for (mode in count_modes) {
    scales <- calibration[[mode]]$scales
    stopifnot(identical(scales$key,s$key))
    for (population in c("active","historic")) {
      y <- me3_counts(age,mode,population,s)$counts
      options <- model_options(age,mode,population)
      for (i in seq_len(nrow(options))) {
        specification <- options[i]
        lib <- scales[[specification$scale]]
        # me3_change estimates the two tests from one robust edgeR
        # quasi-likelihood fit. See the model coefficients and each
        # excluded summit in the saved result, including strict runs.
        model <- me3_change(y,s,lib,specification$model,specification$filter,
                            age,mode,population,specification$scale)
        print(model$qc[,.(stage,mode,population,scale,model,filter,n,n_total,gain,loss,gain2,loss2)])
        fits[[length(fits)+1L]] <- model
      }
    }
  }
  print(fits[[1L]]$table[1:3,.(landmark,logFC,FDR,p_twofold,fdr_twofold)])
  save_changes(fits,paste0("raw_",age,"_change"))
}
cat("Saved age-specific comparisons under",out,"\n")
