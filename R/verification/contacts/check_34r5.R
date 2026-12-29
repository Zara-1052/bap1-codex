# Rscript verification/contacts/check_34r5.R
# The original corrected these populations before fitting. Only the
# full-annotation fits have historical estimates. Quantify the additional
# sensitivity and verify the independently available no-coding group.
source("verification/contacts/axis_comparison.R")
folder <- file.path(axis_tables,"coding_only")
maps <- readRDS(file.path(folder,"eligibility.rds"))
checks <- list()
for (label in names(maps$coding_only)) {
    first <- maps$coding_only[[label]]
    second <- maps$full[[label]]
    stopifnot(!any(!first & second))
}
checks$eligibility <- check_columns(as.data.table(maps$full),readRDS(file.path(axis_tables,"rna_adjust_design.rds"))$eligible,
             "final eligibility",fields = names(maps$full))
for (table in c("models","gains","residual")) {
    early <- fread(file.path(folder,paste0(table,".tsv")))[cohort == "no_gene"]
    same <- fread(file.path(axis_prior,paste0("rna_adjust_",table,".tsv")))[cohort == "no_coding"]
    criteria <- switch(table,models = c("outcome","model"), gains = c("outcome","model1","model2"),
                       residual = c("outcome","adjustment","x"))
    checks[[table]] <- check_columns(early,same,paste("positive control",table),criteria,
        fields = setdiff(names(same),"cohort"),exact = c("n","chrom_better","chrom_total"),
        tolerance = 1e-9,relative = 5e-10)
}
changes <- list()
for (table in c("models","gains","residual","ablation_models","ablation_gains","ranks")) {
    key <- if (endsWith(table,"models")) c("cohort","outcome","model") else
        if (endsWith(table,"gains")) c("cohort","outcome","model1","model2") else
        if (table == "residual") c("cohort","outcome","adjustment","x") else c("cohort","predictor","response")
    name <- if (table == "ranks") "rna_context_rank" else if (startsWith(table,"ablation_"))
        paste0("rna_",table) else paste0("rna_adjust_",table)
    old <- fread(file.path(folder,paste0(table,".tsv")))
    new <- fread(file.path(axis_tables,paste0(name,".tsv")))
    pairs <- merge(old,new,by = key,suffixes = c("_coding","_full"))
    stopifnot(nrow(pairs) == nrow(old), all(pairs$n_coding >= pairs$n_full))
    for (field in intersect(names(old),c("q2","rho","delta_q2","p025","p975","residual_rho","residual_r","raw_rho","chrom_better"))) {
        a <- pairs[[paste0(field,"_coding")]]
        b <- pairs[[paste0(field,"_full")]]
        changes[[paste(table,field)]] <- cbind(table = table,pairs[, ..key],field = field,
            pairs[, .(n_coding,n_full)],coding_only = a,full = b,delta = b - a,
            sign_change = sign(a) != sign(b))
    }
}
all <- rbindlist(changes,fill = TRUE)
write_precise(all,"verification/contacts/34r5_changes.tsv")
print(all[, .(n = .N,max_change = max(abs(delta)),signs = sum(sign_change)),by = .(field)])
print(all[table == "gains" & field == "delta_q2" & model1 == "base_RNA" & outcome == "fraction",
      .(cohort,n_coding,n_full,coding_only,full,delta)])
write_comparisons(checks,"34r5.tsv")
