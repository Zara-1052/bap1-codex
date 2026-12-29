# Rscript verification/contacts/check_34r2a.R
# Compare all predictions from the archived 140 folds. Requiring exact
# identity is justified by the identical design hashes and frozen tree
# implementation. Partial invocation can only validate a contiguous prefix.
source("verification/contacts/axis_comparison.R")
source("34_regional/rna_inputs.R")
d <- rna_inputs()
design <- readRDS(file.path(axis_tables,"rna_adjust_design.rds"))
digests <- fread("verification/contacts/34r1_digests.tsv")
stopifnot(nrow(digests) == 140L, all(digests$actual == digests$expected))
group <- Sys.getenv("RNA_TREE_CHECK_GROUP","both")
groups <- if (group == "both") c("all","no_ATAC") else match.arg(group,c("all","no_ATAC"))
checks <- list()
for (population in groups) {
    x <- d[design$eligible[[population]]]
    fold <- as.integer(sub("^chr","",x$chrom)) %% 5L
    count <- 0L
    for (outcome in c("fraction","total")) for (model in tree_sets) for (held in 0:4) {
        id <- paste(population,outcome,model,paste0("fold",held),sep = "_")
        path <- file.path(axis_tables,"tree",paste0(id,".rds"))
        if (group != "both" && !file.exists(path)) next
        actual <- readRDS(path)
        expected <- read_npz(file.path(axis_retained,"tree",paste0(id,".npz")))$prediction
        withheld_rows <- which(fold == held)
        q <- x[withheld_rows]
        ref <- data.table(q[, ..bed_keys],observed = q[[rna_targets(population)[[outcome]]]],predicted = expected)
        checks[[id]] <- check_columns(actual,ref,id)
        count <- count + 1L
        order <- match(model,tree_sets) - 1L + if (outcome == "fraction") 0L else 7L
        stopifnot(count == 1L + order * 5L + held)
    }
    cat(population,count,"complete folds\n")
}
path <- if (group == "both") "34r2a.tsv" else paste0("34r2a_",group,"_",length(checks),".tsv")
write_comparisons(checks,path)
