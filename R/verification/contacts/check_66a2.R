# Rscript verification/contacts/check_66a2.R
# Compare every source digest, gene, count, coverage threshold and decision.
# The source printed 12 digits. Mean coverage can lose half a printed digit.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg/results"
em <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "emseq-repo/results")
d <- readRDS(file.path(out, "deep_observations.rds"))
old <- fread(file.path(prior,"deep_gene.tsv.gz"))
raw <- fread(file.path(prior,"deep_counts.tsv.gz"))
current <- fread(file.path(out,"deep_counts.tsv.gz"))
checks <- list(check_columns(current, raw, "all count cells", keys = c("gene_id","sample_id")),
       check_columns(d$genes, old, "coverage and membership", fields = names(d$genes),
             relative = 5.01e-12, exact = grep("(_cov|_sites|length|start|end)$", names(d$genes), value = TRUE)[
                         !grepl("mean", grep("(_cov|_sites|length|start|end)$", names(d$genes), value = TRUE))]))
differential <- file.path(c(em, file.path(em,"ca")), "03_differential/mch_differential_results.tsv")
files <- c(fread(file.path(out,"assay_control_inputs.tsv"))$path,
           fread(file.path(out,"deep_count_inputs.tsv"))$path, differential)
manifest <- data.table(path = files, size = file.size(files),
                       sha256 = vapply(files, function(p) digest::digest(file = p, algo = "sha256"), ""))
write_precise(manifest,"verification/contacts/66a2_inputs.tsv")
checks$inputs <- check_columns(manifest, fread(file.path(prior,"deep_inputs.tsv")), "all sources", "path")
for (i in 1:2) {
    context <- c("CH","CA")[i]
    rates <- d$rates[[context]]
    take <- d$genes[[paste0(context,"_pass")]]
    observed <- as.data.table(rates[take, ] / 100)
    setnames(observed, paste0(colnames(rates), "_mch"))
    observed[, gene_id := d$genes$gene_id[take]]
    observed[, mch_diff := (rowMeans(rates[take, 5:8]) - rowMeans(rates[take, 1:4])) / 100]
    checks[[context]] <- check_columns(observed, fread(differential[i]), paste(context, "lab proportions"),
                            "gene_id", fields = names(observed), tolerance = 1e-12)
}
write_comparisons(checks, "66a2.tsv")
