# From research/R after replay_63_full.py   Rscript verification/rna/check_63hi.R
source("verification/rna/retention_checks.R")
expected <- read_tsv(original,"genotype_chromatin_full")
measured <- read_tsv(tables,"observations")
checks <- list(compare_sheet(measured,expected[names(measured)],"unrounded observations"))
for (name in c("round0","round1","phi","genotype_chromatin_full","mark_levels")) {
  new <- read_tsv(historical,name)
  old <- read_tsv(original,name)
  limits <- grep("_(lo|hi)$|^(lo|hi)$",names(old),value=TRUE)
  checks[[name]] <- retention_check(new,old,paste("unrounded",name),root_fields=limits)
  if (name %in% c("genotype_chromatin_full","mark_levels")) {
    saved <- read_tsv(study,name)
    checks[[paste(name,"4g")]] <- compare_sheet(printed(new),saved,paste("published",name),atol=0,rtol=0)
  }
}
write_checks(do.call(rbind,checks),"verification/rna/63hi.tsv")
