# From research/R after replay_67_animals.py   Rscript verification/rna/check_67h.R
source("verification/rna/snp_checks.R")
checks <- list()
for (variant in c("shared","all_union")) {
  src <- file.path("verification/rna/iterations/67_animals",variant)
  now <- if (variant=="shared") current67 else "67_snp_blocks/earlier/all_union"
  recorded <- readRDS(file.path(now,"library_windows.rds"))
  for (field in c(dose="measured",depth="depth",confident="confidence")) {
    values <- switch(field,measured=recorded$dose,depth=recorded$depth,confidence=recorded$confident)
    old <- read67(paste0(field,".tsv.gz"),src)
    stopifnot(identical(paste(old$chrom,old$mb,sep=":"),rownames(values)))
    checks[[paste(field,variant)]] <- compare_sheet(as.data.frame(values),old[-(1:2)],paste(variant,field),atol=0,rtol=0)
  }
  for (name in c("animals.tsv","pairwise_concordance.tsv","animal_dosage.tsv.gz")) {
    x <- read67(name,now)
    checks[[paste(name,variant)]] <- compare_sheet(x,read67(name,src),paste(variant,name))
    if (variant=="shared") checks[[name]] <- release67(name,x)
  }
  # Reconstruct the winner of each depth tie with an explicit ordered scan.
  winner <- readRDS(file.path(now,"choices.rds"))
  animals <- read67("animals.tsv",now)
  for (i in seq_len(nrow(animals))) {
    ids <- strsplit(animals$libraries[i],",",fixed=TRUE)[[1]]
    best <- rep(-1,nrow(recorded$dose))
    who <- value <- rep(NA_real_,length(best))
    for (lib in ids) {
      take <- !is.na(recorded$dose[,lib]) & recorded$depth[,lib]>best
      best[take] <- recorded$depth[take,lib]
      who[take] <- match(lib,colnames(recorded$dose))
      value[take] <- recorded$dose[take,lib]
    }
    stopifnot(identical(unname(winner$selected[,i]),who),identical(unname(winner$dose[,i]),value))
  }
  cat(variant,sum(winner$tied),"ties verified\n")
}
write_checks(do.call(rbind,checks),"verification/rna/67h.tsv")
