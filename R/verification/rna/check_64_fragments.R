# From research/R after replay_64_models.R in R_env
# Rscript verification/rna/check_64_fragments.R
source("verification/rna/atac_model_checks.R")
checks <- list()
for (table in c("fullpeak","summit")) {
  folder <- file.path("64_atac/models",table)
  x <- read64("de_summary.tsv",folder)
  old <- read64(paste0("de_summary_",table,".tsv"),audit64)
  stopifnot(identical(x$design,old$design),identical(x$size_factors,old$size_factors))
  digits <- c(pct_up=2,pct_down=2,up_share=3,median_lfc=4,sf_mut_over_ctrl_log2=4)
  for (name in names(digits)) x[[name]] <- round(x[[name]],digits[[name]])
  checks[[paste(table,"display")]] <- compare_sheet(x,old,paste(table,"summary"),atol=0,rtol=0)
  for (kind in c("size_factors","calibration","de_calls")) {
    ext <- if (kind=="size_factors") ".tsv" else ".tsv.gz"
    x <- read64(paste0(kind,ext),folder)
    y <- read64(paste0(kind,"_",table,ext),audit64)
    if (kind=="de_calls") {
      # Historical signif(,4) passed through data.table's short decimal
      # writer. Our 17-digit export keeps differences in the binary tail.
      # Compare each published digit exactly. Unrounded fits, threshold
      # decisions and signs are checked below against the intercepted fits.
      for (field in grep("_padj$",names(x),value=TRUE)) {
        stopifnot(identical(x[[field]]<.05,y[[field]]<.05),
                  identical(x[[field]]==0,y[[field]]==0))
        x[[field]] <- sprintf("%.4g",x[[field]])
        y[[field]] <- sprintf("%.4g",y[[field]])
      }
    }
    checks[[paste(table,kind)]] <- compare_sheet(x,y,paste(table,kind),
        atol=if (kind=="de_calls") 0 else 1e-12,rtol=if (kind=="de_calls") 0 else 1e-12)
  }
  for (i in seq_len(nrow(old))) {
    label <- paste0(old$size_factors[i],if (old$design[i]=="~genotype") "" else "+date")
    file <- file.path(folder,paste0(label,".rds"))
    checks[[paste(table,label)]] <- model_evidence(file,table,i)
  }
}
folder <- "64_atac/models/fullpeak"
for (name in c("per_library_offsets.tsv","frip.tsv")) {
  x <- read64(name,folder)
  y <- read64(name,audit64)
  rounded <- intersect(names(x),c("offset_full_library","offset_RLE","chrM_share_q15","FRiP_autosomal","FRiP_vs_bam"))
  for (field in rounded) x[[field]] <- round(x[[field]],4L)
  checks[[name]] <- compare_sheet(x,y,name,atol=0,rtol=0)
}
extra <- read64("de_extra.tsv",folder)
y <- read64("de_extra.tsv",audit64)
extra$recovered_same_sign <- extra$both_sig_same_dir
extra$up_share <- round(extra$up_share,3L)
extra$median_lfc <- round(extra$median_lfc,4L)
checks$extra <- compare_sheet(extra[names(y)[-1]],y[-1],"extra",atol=0,rtol=0)
for (i in 1:3) checks[[paste("extra",i)]] <- model_evidence(
                  file.path(folder,paste0(extra$variant[i],".rds")),"de_extra",i)
write_checks(do.call(rbind,checks),"verification/rna/64_fragments.tsv")
