# From research/R after replay_63_corrected.py   Rscript verification/rna/check_63i2.R
source("verification/rna/retention_checks.R")
fixed <- file.path(chapter,"corrected")
recorded <- "verification/rna/iterations/63_recorded_full"
checks <- list()
for (name in c("genotype_chromatin_full","mark_levels")) {
  value <- read_tsv(fixed,name)
  target <- read_tsv(recorded,name)
  limits <- grep("_(lo|hi)$|^(lo|hi)$",names(target),value=TRUE)
  checks[[name]] <- retention_check(value,target,name,root_fields=limits)
}
core <- read_tsv(fixed,"genotype_chromatin_full")
markers <- read_tsv(recorded,"all_markers")
markers$library <- core$library
extra <- read_tsv(fixed,"ctrl3_marker_included")
checks$markers <- compare_sheet(extra,markers[markers$library %in% extra$library,],"marker inclusion")
old <- read_tsv(historical,"genotype_chromatin_full")
idx <- old$verdict=="consistent"
cat("Of",sum(idx),"originally consistent,",sum(old$class2[idx]==old$class2_phi2[idx]),
    "retain class with effective counts halved\n")
print(core[core$verdict!=old$verdict,c("library","class2","verdict")])
print(core[core$verdict=="MISMATCH_corroborated",c("library","class2","verdict")])
stopifnot(setequal(core$library[core$verdict!=old$verdict],c("H2AK119ubLateCtrl3","H2AK119ubLateMut2")),
          identical(core$library[core$verdict=="MISMATCH_corroborated"],"ATAC_mut1"))
write_checks(do.call(rbind,checks),"verification/rna/63i2.tsv")
