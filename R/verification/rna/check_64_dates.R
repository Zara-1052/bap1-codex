# Rscript verification/rna/check_64_dates.R from research/R with R_env
source("verification/rna/atac_model_checks.R")
out <- "64_atac/replication"
checks <- list()
for (plan in c("by_date","omit_control","heldout")) {
  old <- switch(plan,by_date="de_by_date",omit_control="de_drop_ctrl6",heldout="de_heldout_dates")
  x <- read64(paste0(plan,".tsv"),out)
  y <- read64(paste0(old,".tsv"),audit64)
  if (plan=="heldout") {
    x$median_lfc_other_date <- round(x$median_lfc_other_date,4L)
    x$pct_same_sign <- round(x$pct_same_sign,1L)
  } else {
    x$median_lfc <- round(x$median_lfc,4L)
    x$up_share <- round(x$up_share,3L)
    for (index in seq_len(nrow(x))) {
      group <- x[[1]][index]
      label <- paste(group,x$size_factors[index],sep="_")
      program <- if (plan=="by_date") "de_dates" else "de_drop_ctrl6"
      checks[[label]] <- model_evidence(file.path(out,paste0(label,".rds")),program,index)
    }
  }
  checks[[plan]] <- compare_sheet(x[names(y)],y,plan,atol=0,rtol=0)
}
log <- trimws(readLines(file.path(study64,"logs/de_dates.log")))
a <- read64("pooled_selection.tsv",out)
b <- subset(read64("reference_positive.tsv",out),called_in==250310)
pooled <- sprintf("%s : Spearman r of date-specific lfc (all peaks) %.3f ; sign agreement among ~date+genotype calls (selection-dependent, not a replication test) %d / %d",
                   a$scale,a$all_spearman,a$same_sign,a$selected)
positive <- sprintf("%s : among peaks with 250310 padj>=0.5, fraction with positive lfc at 250731: %.3f n %d",
                      b$scale,b$fraction_positive,b$n)
checks$logs <- compare_sheet(data.frame(line=c(pooled,positive)),
        data.frame(line=grep("Spearman|among peaks",log,value=TRUE)),"date diagnostics")
write_checks(do.call(rbind,checks),"verification/rna/64_dates.tsv")
