# Rscript verification/rna/check_64_width.R from research/R after replay_64_width_fit.py
source("verification/rna/atac_checks.R")
matrices <- readRDS(file.path(tables64,"alignment_matrices.rds"))
samples <- read64("libraries.tsv")
saf <- read64("fullpeak.saf")
new <- "64_atac/featurecounts_bed"
updated <- read64("bed_fullpeak.saf",new)
checks <- list()
saf$Start <- saf$Start+1L
checks$bed <- compare_sheet(updated,saf,"BED start+1",atol=0,rtol=0)
for (unit in c("reads","frags")) {
  x <- matrices[[paste0("bed_",unit)]]
  y <- read64(paste0("fc_",unit,".txt.gz"),new,1L)
  stopifnot(identical(rownames(x),y$Geneid),identical(names(y)[7:18],samples$bam),
            identical(samples$library,colnames(x)),identical(y$Chr,saf$Chr),identical(y$Start,saf$Start),
            identical(y$End,saf$End),all(y$Length==y$End-y$Start+1L))
  observed <- as.data.frame(x)
  expected <- setNames(y[7:18],names(observed))
  checks[[unit]] <- compare_sheet(observed,expected,paste("BED sorted and name-paired",unit),atol=0,rtol=0)
}
replay <- "verification/rna/iterations/64_width_fit"
for (name in c("v2_sample_counts.tsv","v2_sample_counts_conc.tsv")) {
  checks[[name]] <- compare64(name,verify64)
  checks[[paste0("replay_",name)]] <- compare64(name,replay,label=paste("width replay",name))
}
x <- read64("width_draws.tsv")
y <- read64("v2_sample_counts_conc.tsv",verify64)
stopifnot(identical(x$rid,y$rid),identical(x$label,y$wbin),!anyDuplicated(x$rid))
take <- with(y,Conc>3 & is.finite(off_reads) & is.finite(off_frags) & is.finite(off_reads_pp))
support <- read64("width_support.tsv")
stopifnot(identical(support$eligible,take),identical(support$rid,y$rid))
checks$scale_export <- compare64("v7_fitted_sizefactors.tsv",verify64,atol=0,rtol=0)
checks$scale <- compare_sheet(read64("scale_precision.tsv"),read64("scales.tsv",replay),
                              "unrounded library sizes",atol=1e-9,rtol=1e-9)
for (mode in c("reads","frags")) {
  name <- paste0("residual_",mode,".tsv.gz")
  checks[[name]] <- compare64(name,replay,label=paste("unrounded residuals",mode),
      atol=1e-9,rtol=1e-9)
}
write_checks(do.call(rbind,checks),"verification/rna/64_width.tsv")
