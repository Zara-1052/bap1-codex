# From research/R in cleave run   Rscript verification/rna/check_16op_draws.R
source("verification/rna/check_table.R")
source("16_external_rna/public_models.R")
out <- "16_external_rna/stages"
ref <- "verification/rna/reference_16op"
comparisons <- matrices <- list()
for (phase in c("fans_confirmed","TRAP_KD")) {
  for (measure in if (phase == "TRAP_KD") "exon" else c("exon","body","introns")) {
    prefix <- file.path(out,phase,paste0("full_",measure,"_"))
    label <- paste(phase,measure,sep = "_")
    reference <- file.path(ref,label)
    current <- read_check(paste0(prefix,"partial_draws.tsv"))
    historical <- read_check(paste0(reference,"_draws.tsv"))
    comparisons[[paste0(label,"_draws")]] <- compare_sheet(current[names(historical)],historical,paste(label,"draws"))
    comparisons[[paste0(label,"_assignments")]] <- compare_sheet(paste0(prefix,"split_assignments.tsv"),
                             paste0(reference,"_assignments.tsv"),paste(label,"assignments"))
    designs <- readRDS(paste0(prefix,"designs.rds"))
    for (age in rna_ages) for (span in c("all","long")) {
      key <- paste(age,if (span == "all") "all" else ">=100kb")
      old <- data.table::fread(paste0(reference,"_",age,"_",span,".tsv.gz"),nThread = 1,data.table = FALSE)
      design <- designs[[key]]
      x <- design$normal_specificity
      y <- as.matrix(old[-1])
      stopifnot(identical(design$gid,old$gid),identical(dim(x),dim(y)))
      # Category headings use interval names in pandas and ordinal names
      # in R. Compare in design order and test every binary decision exactly.
      indicator <- grep("^(length|baseline|const)",colnames(x))
      matrices[[paste(label,key)]] <- data.frame(label,key,n = nrow(y),columns = ncol(x),
        different_indicators = sum(x[,indicator] != y[,indicator]),
        max_abs = max(abs(x-y)),different_bases = sum(design$base != x[,seq_len(ncol(design$base))]))
    }
  }
}
report <- do.call(rbind,matrices)
write.table(report,"verification/rna/16op_designs.tsv",row.names = FALSE,quote = FALSE,sep = "\t")
write_checks(do.call(rbind,comparisons),"verification/rna/16op_draws.tsv")
print(report)
stopifnot(all(report$different_indicators == 0L),all(report$different_bases == 0L),all(report$max_abs < 1e-9))
