# Rscript verification/rna/check_29mg01.R
# Compare full transcript assignments as well as counts and labels.
source("verification/rna/panel_checks.R")
source("shared/precision.R")
out <- "29_merged_genes/tables"
prior <- "verification/rna/iterations/29_merged"
actual <- function(name) read_panel_check(file.path(out,name))
original <- function(name) read_panel_check(file.path(prior,name))
coords <- c("chrom","start","end")
checks <- list(compare_sheet(actual("transcript_assignments.tsv.gz"),original("assignments.tsv.gz"),
                  "transcripts",atol=0,rtol=0),
   compare_sheet(actual("unions.tsv.gz"),original("unions.tsv.gz"),"unions",key=coords,atol=0,rtol=0),
   compare_sheet(actual("reported.tsv.gz"),original("reported.tsv.gz"),"reports",
                 signed="Fold",hits="FDR",atol=1e-12,rtol=1e-12),
   compare_sheet(actual("non_mito.tsv.gz"),original("non_mito.tsv.gz"),"non-mitochondrial",
                 signed="Fold",hits="FDR",atol=1e-12,rtol=1e-12),
   compare_sheet(actual("checked.tsv"),"../reviews/merged_genes/checked.tsv","published_counts",atol=0,rtol=0))
write_checks(do.call(rbind,checks),"verification/rna/29mg01.tsv")
# Reconcile every unreported interval and the independent change of
# denominator with the Bioframe assignments.
all <- fread(file.path(prior,"unions.tsv.gz"))
selected <- fread(file.path(prior,"reported.tsv.gz"))
omitted <- all[!selected,on=coords]
new <- fread(file.path(out,"absent_from_report.tsv.gz"))
stopifnot(nrow(omitted)==nrow(new),nrow(omitted[!new,on=coords])==0L)
impact <- fread(file.path(out,"label_impact.tsv"))
reported <- fread(file.path(prior,"non_mito.tsv.gz"))
member <- reported[coding>0L]
for (k in c("gain","loss","other"))
  stopifnot(impact[[k]][2L]==sum(member$state==k))
stopifnot(impact$n[2L]==nrow(member))
print(impact)
