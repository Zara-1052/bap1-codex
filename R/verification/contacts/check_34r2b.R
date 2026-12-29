# Rscript verification/contacts/check_34r2b.R
# Original uncheckpointed jobs ended before their last two total
# models. Retain that limit. Compare every printed score to the nearest
# 1e-5 and all completed tables to the original ten significant digits.
source("verification/contacts/axis_comparison.R")
logs <- "../investigations/contacts/logs"
checks <- list()
prior <- list()
for (group in c("all","no_ATAC")) {
    file <- paste0("rna_tree_",group,".tsv")
    metrics <- fread(file.path(axis_tables,file))
    keys <- c("cohort","outcome","model")
    checks[[group]] <- check_axis_table(file,keys,tolerance = 1e-12)
    gains <- paste0("rna_tree_gains_",group,".tsv")
    checks[[gains]] <- check_axis_table(gains,c("cohort","outcome","model1","model2"),tolerance = 1e-12)
    log <- if (group == "all") "rna_adjust-trees_all.log" else "rna_adjust-trees_mask.log"
    for (source in c(log,"tree_cv-checkpointed.log","tree_cv-verify.log")) {
        lines <- readLines(file.path(logs,source),warn = FALSE)
        recorded <- grep(paste0("^",group," (total|fraction) [^ ]+ [-0-9.]+"),lines,value = TRUE)
        old <- fread(text = paste(recorded,collapse = "\n"),header = FALSE,select = 1:4,
                     col.names = c(keys,"q2"),fill = TRUE)
        idx <- metrics[old,on = keys,which = TRUE]
        stopifnot(!anyNA(idx), !anyDuplicated(idx))
        checks[[paste(group,source)]] <- check_columns(metrics[idx],old,source,keys,tolerance = 5.001e-6)
        prior[[paste(group,source)]] <- data.table(source,metrics[, ..keys],recorded = seq_len(nrow(metrics)) %in% idx)
    }
}
fwrite(rbindlist(prior),"verification/contacts/34r2b_log_coverage.tsv",sep = "\t")
write_comparisons(checks,"34r2b.tsv")
