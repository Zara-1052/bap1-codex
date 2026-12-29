# From research/R after replay_63_{full,corrected}.py   Rscript verification/rna/check_63jkl.R
source("verification/rna/retention_checks.R")
corrected <- file.path(chapter,"corrected")
recorded <- "verification/rna/iterations/63_recorded_full"
checks <- list()
for (name in c("animal_groups","ring1b_pairs","ring1b_pooled","ring1b_direct_contrast",
               "fastq_compare","genotype_chromatin","summary_by_group")) {
  new <- read_tsv(if (startsWith(name,"ring1b")) tables else historical,name)
  old <- read_tsv(study,name)
  checks[[name]] <- compare_sheet(printed(new),old,paste("published",name),atol=0,rtol=0)
  if (!name %in% c("genotype_chromatin","summary_by_group")) {
    unrounded <- read_tsv(original,name)
    roots <- if (name=="animal_groups") character() else c("pooled_or","lo","hi")
    checks[[paste("unrounded",name)]] <- retention_check(new,unrounded,paste("unrounded",name),root_fields=roots)
  }
}
checks$animals <- compare_sheet(read_tsv(corrected,"animal_groups"),read_tsv(recorded,"animal_groups"),
                                "corrected animal groups")
for (folder in c(historical,corrected)) {
  classes <- read_tsv(folder,"fastq_classification")
  stopifnot(all(classes$full==classes$four_digits))
}
# Verify the corrected cross-cohort counts and intervals independently
# by matching the retained adult controls with the original estimator.
x <- read_tsv(corrected,"fastq_compare")
d <- read_tsv(recorded,"genotype_chromatin_full")
d$excluded_from_reference <- as.logical(d$excluded_from_reference)
for (i in seq_len(nrow(x))) {
  y <- x[i,]
  treatment <- d[d$library==y$library,]
  idx <- d$mark==treatment$mark & paste(d$stage,d$label,sep="_")==y$reference
  refs <- d[idx & (d$stage=="P12" | !d$excluded_from_reference),]
  flank <- paste0("flank_",y$flank)
  stopifnot(nrow(refs)==y$n_ref,sum(refs$core)==y$ref_core,sum(refs[[flank]])==y$ref_flank,
            treatment$core==y$core,treatment[[flank]]==y$flank_n,
            y$odds_ratio==(y$core/y$flank_n)/(y$ref_core/y$ref_flank))
}
checks$cross <- retention_check(x,read_tsv(recorded,"fastq_compare"),"corrected cross-cohort",root_fields=c("lo","hi"))
prev <- read_tsv(historical,"genotype_chromatin")
next_version <- read_tsv(corrected,"genotype_chromatin")
changed <- prev$library[prev$verdict!=next_version$verdict]
print(changed)
stopifnot(setequal(changed,c("H2AK119ubLateCtrl3","H2AK119ubLateMut2","H3K27ac_260812_i18_Bap1_mut")))
write_checks(do.call(rbind,checks),"verification/rna/63jkl.tsv")
