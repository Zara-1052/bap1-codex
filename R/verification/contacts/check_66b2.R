# Rscript verification/contacts/check_66b2.R
# Check both reruns independently against their own archived results.
# Within a version the same model, software and observations should give
# the same estimates to 1e-10 plus 1e-12 relative. Calls and signs exact.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg/results"
references <- c("4.4.0" = prior, "4.0.16" = file.path(prior,"original_edge"))
tests <- diagnostics <- changed <- list()
for (version in names(references)) {
    folder <- file.path(out, paste0("edge_", version))
    reference <- references[[version]]
    metrics <- fread(file.path(reference,"edge_sensitivity.tsv"))
    actual <- fread(file.path(folder,"edge_sensitivity.tsv"))
    tests[[version]] <- check_columns(actual, metrics, paste("summary", version),
         c("context","method"), tolerance = 1e-10, relative = 1e-12,
         exact = c("n", grep("^n_", names(metrics), value = TRUE)))
    for (name in c("CH","CA","CY")) {
        file <- paste0("edge_",name,".tsv.gz")
        x <- fread(file.path(folder, file))
        y <- fread(file.path(reference, file))
        test <- paste(version, name)
        tests[[test]] <- check_columns(x, y, test, "gene_id", tolerance = 1e-10, relative = 1e-12)
        stopifnot(identical(x$gene_id, y$gene_id))
        entries <- readRDS(file.path(folder, paste0(name, "_fits.rds")))
        for (method in names(entries)) {
            f <- entries[[method]]
            stopifnot(qr(f$design)$rank == ncol(f$design), nrow(f$design) == 8L)
            beta <- paste0(method, "_logFC")
            q <- paste0(method, "_FDR")
            stopifnot(all(sign(x[[beta]]) == sign(y[[beta]])),
                      all((x[[q]] < .05) == (y[[q]] < .05)))
        }
        if (name == "CY") next
        lab <- fread(file.path(out, "lab", paste0(name, "_differential.tsv.gz")))
        j <- match(x$gene_id, lab$gene_id)
        stopifnot(!anyNA(j), nrow(lab) == nrow(x))
        comparison <- data.table(version, context = name, gene_id = x$gene_id, logFC = x$lambda_logFC,
                  logFC_lab = lab$edger_logFC[j], FDR = x$lambda_FDR, FDR_lab = lab$edger_fdr[j])
        comparison[, changed := (FDR < .05) != (FDR_lab < .05)]
        comparison[, changed_sign := sign(logFC) != sign(logFC_lab)]
        diagnostics[[test]] <- comparison[, .(version = version[1], context = context[1], n = .N,
             max_logFC = max(abs(logFC - logFC_lab)), max_q = max(abs(FDR - FDR_lab)),
             changed_calls = sum(changed), changed_signs = sum(changed_sign))]
        changed[[test]] <- comparison[changed | changed_sign]
    }
}
summary <- rbindlist(diagnostics)
print(summary)
stopifnot(identical(summary$changed_calls, c(1550L,694L,0L,0L)))
write_precise(summary, "verification/contacts/66b2_versions.tsv")
write_precise(rbindlist(changed), "verification/contacts/66b2_changed_calls.tsv.gz")
write_comparisons(tests, "66b2.tsv")
