# 29_me1_design/section_29md02_collection_effects.R
# How do collection, sex and normalization change the estimated H3K27me1 effect?
# Unit    one expressed or unexpressed coding interval or reported autosomal RefSeq union per model
# Inputs  29md01 ordered counts and libraries, 29c13 measured baseline model
# Outputs 29_me1_design/tables/ coding and RefSeq effects, designs, offsets and omitted intervals
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md02_collection_effects.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("29_me1_design/collection_models.R")
out <- me1_root
regions <- c("coding","ref_raw")
coding <- fread("29_coding/tables/coding_me1_models.tsv.gz",dec=".")
print(sessionInfo())

# 29md02.1  Contrast the documented adjustment with a genotype-only model ----
# Equal sample counts within strata allow both designs. Unmodeled
# date variation enters the residual variance of the simpler fit.
meta <- me1_input("coding")$meta
print(me1_design(meta,"main"))
print(me1_design(meta,"interaction"))

# 29md02.2  Fit six designs and leave individual coding libraries out ----
# Retain full-depth and TMM versions. A reported change above
# half a log2 unit requires a separate threshold test. Omission
# fits do not run that test and retain missing values.
for (region in regions) {
  set.seed(871443L)
  panel <- me1_input(region)
  y <- panel$counts
  s <- panel$meta
  tests <- list()
  for (method in scales) {
    for (rule in me1_rules) {
      keep <- if (rule %in% c("P63","P78")) s$age==rule else rep(TRUE,nrow(s))
      label <- paste(method,rule,sep="_")
      tests[[label]] <- contrast_fit(y[,keep],s[keep],region,method,rule,rule)
    }
    if (region=="coding") for (j in seq_len(nrow(s))) {
      tag <- paste0("omit",j)
      tests[[paste(method,tag,sep="_")]] <- contrast_fit(y[,-j],s[-j],region,method,"main",tag,
                                                        removed=s$key[j],strong=FALSE)
    }
  }
  estimates <- rbindlist(lapply(tests,"[[","estimates"))
  overview <- rbindlist(lapply(tests,"[[","summary"))
  offsets <- rbindlist(lapply(tests,"[[","offsets"))

  # 29md02.3  Confirm the shared fit before reading the alternatives ----
  for (method in if (region=="coding") scales else "depth") {
    prior <- coding[model==paste(region,"map30",method,"main",sep="_")]
    current <- estimates[model==paste(region,method,"main",sep="_")]
    stopifnot(identical(prior$id,current$id),max(abs(prior$logFC-current$logFC))<1e-7,
             max(abs(prior$q-current$q))<1e-6)
  }
  print(overview[omit=="",.(model,kept,n_sig,gain,loss,gain_half,loss_half)])
  prefix <- file.path(out,paste0("me1_",region,"_"))
  write_precise(estimates,paste0(prefix,"estimates.tsv.gz"))
  write_precise(overview,paste0(prefix,"designs.tsv"))
  write_precise(offsets,paste0(prefix,"offsets.tsv"))
  saveRDS(lapply(tests,function(x)x[c("design","excluded")]),paste0(prefix,"eligibility.rds"))
}
cat("Saved both families in",out,"\n")
