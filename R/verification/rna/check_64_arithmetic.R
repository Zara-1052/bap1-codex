# From research/R with R_env and the original DESeq2 installation
# after replay_64_models.R with ATAC_REPLAY_MEAN=arithmetic for all five audit sources.
# Rscript verification/rna/check_64_arithmetic.R
source("verification/rna/atac_model_checks.R")
replay <- "verification/rna/iterations/64_arithmetic"
original_model <- function(program,index) file.path(replay,program,sprintf("fit_%02d.rds",index))
checks <- list()
new <- "64_atac/arithmetic"
for (group in c("fullpeak","summit")) {
  folder <- file.path(new,"models",group)
  summary <- read64("de_summary.tsv",folder)
  tags <- with(summary,paste0(size_factors,ifelse(design=="~genotype","","+date")))
  for (i in seq_along(tags)) {
    name <- paste(group,tags[i])
    checks[[name]] <- model_evidence(file.path(folder,paste0(tags[i],".rds")),group,i)
  }
}
extra <- c("guessed","doubled","proper")
for (i in seq_along(extra)) {
  path <- file.path(new,"models/fullpeak",paste0(extra[i],".rds"))
  checks[[extra[i]]] <- model_evidence(path,"de_extra",i)
}
for (table in c("by_date","omit_control")) {
  path <- file.path(new,"replication")
  program <- if (table=="by_date") "de_dates" else "de_drop_ctrl6"
  records <- read64(paste0(table,".tsv"),path)
  for (i in seq_len(nrow(records))) {
    model <- paste(records[[1]][i],records$size_factors[i],sep="_")
    checks[[model]] <- model_evidence(file.path(path,paste0(model,".rds")),program,i)
  }
}
x <- read64("heldout.tsv",file.path(new,"replication"))
y <- read64("de_heldout_dates.tsv",file.path(replay,"de_dates/results"))
x$median_lfc_other_date <- round(x$median_lfc_other_date,4)
x$pct_same_sign <- round(x$pct_same_sign,1L)
checks$holdout <- compare_sheet(x[names(y)],y,"repaired date comparison",atol=0,rtol=0)
# The two end points of 64l3 were refitted with a constant Wald
# contrast. 64h2 uses name= rather than contrast=, so additionally
# check the actual full result and the divisor before interpreting it.
for (unit in c("geometric_outer","arithmetic_outer","arithmetic_either_end")) {
  x <- readRDS(file.path("64_atac/read_models/definitions",paste0(unit,".rds")))
  file <- switch(unit,geometric_outer="64_atac/models/fullpeak/guessed.rds",
       arithmetic_outer="64_atac/arithmetic/models/fullpeak/guessed.rds",
       arithmetic_either_end="64_atac/read_models/reported/as_run_guess_frags_autosomal.rds")
  y <- readRDS(file)
  stopifnot(identical(rownames(x$design),rownames(y$design)),all(x$design==y$design),
      all(x$factors==y$factors),identical(x$dispersion,y$dispersion))
  checks[[unit]] <- compare_sheet(x$values,y$values,paste("fragment definitions",unit),atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/64_arithmetic.tsv")
