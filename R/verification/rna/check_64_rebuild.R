# From research/R in mariner_env after 64d on 20b pairs and 64o on sorted BAMs
# Rscript verification/rna/check_64_rebuild.R
source("verification/rna/atac_checks.R")
rebuilt <- "verification/rna/iterations/64_rebuilt"
replay <- "verification/rna/iterations/64_regions"
folder <- "64_atac/mates"
checks <- list()
for (label in c("library_stats.tsv","fragment_lengths.tsv.gz","bins10k.tsv.gz",
                paste0("counts_",rep(c("bins10k","summit","fullpeak","bed_full"),each=2L),
                       "_q",c(0L,15L),".tsv.gz"))) {
  checks[[label]] <- compare64(label,tables64,rebuilt,label=paste("20b to 64d",label),atol=0,rtol=0)
}
regions <- read64("regions.tsv",folder)
checks$selected <- compare_sheet(regions[!is.na(regions$rid),c("set","rid")],
     read64("selected_peaks.tsv",replay),"selected peak IDs",atol=0,rtol=0)
checks$ranges <- compare_sheet(regions[c("set","chr","start","end")],read64("regions.tsv",replay),
                               "all BAM queries",atol=0,rtol=0)
for (source in c(audit64,replay)) {
  name <- "mate_check_by_library.tsv"
  checks[[paste(source,name)]] <- compare64(name,source,folder,label=paste(source,"mate libraries"))
  pooled <- read64("mate_check_summary.tsv",folder)
  old <- read64("mate_check_summary.tsv",source)
  cols <- grep("pct_",names(pooled),value=TRUE)
  pooled[cols] <- lapply(pooled[cols],round,digits=3L)
  checks[[paste(source,"pooled")]] <- compare_sheet(pooled,old,paste(source,"pooled"),atol=0,rtol=0)
}
matrices <- readRDS(file.path(tables64,"alignment_matrices.rds"))
d <- read64("read_signatures.tsv",folder)
for (choice in c("reported","bed")) {
  x <- d[d$definition==choice & !is.na(regions$rid[d$query]),]
  M <- matrices[[if (choice=="reported") "reads" else "bed_reads"]]
  m <- cbind(match(paste0("r",regions$rid[x$query]),rownames(M)),match(x$library,colnames(M)))
  stopifnot(!anyNA(m))
  checks[[choice]] <- compare_sheet(data.frame(reads=x$reads),data.frame(reads=M[m]),
         paste("name-paired vs sorted",choice),atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/64_rebuild.tsv")
