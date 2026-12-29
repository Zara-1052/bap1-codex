# Rscript verification/contacts/check_38j4.R
# Check every reported group including insufficient support. The archived
# pool intervals used 13-digit intermediate values, so allow 1e-10 absolute
# plus 1e-12 relative on percentage points and t-based limits. Membership,
# availability, counts, direction and interval decisions are exact.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
folder <- gene_table_dir
previous <- "../investigations/gene_contacts/results"
checks <- list()
for (file in c("chemistry_check.tsv", "chemistry_pools.tsv")) {
    x <- fread(file.path(folder, file))
    ref <- fread(file.path(previous, file))
    stopifnot(setequal(names(x), names(ref)))
    keys <- c("panel", "minimum", "ranking", "weight", "group", "assay")
    if (file == "chemistry_check.tsv") keys <- c(keys, "samples", "measure")
    value <- if (file == "chemistry_check.tsv") "gap" else "mean"
    for (d in list(x, ref)) {
        d[, decision := lo > 0 | hi < 0]
        d[, direction := sign(get(value))]
    }
    checks[[file]] <- check_columns(x, ref, file, keys, tolerance = 1e-10, relative = 1e-12,
        exact = c("genes", "high_sites", "low_sites", "chromosomes", "direction"))
}
# Independently recover dyad and common-strand eligibility from the archived
# direct records, including the three coverage rules that can fail.
sites <- as.data.table(read_parquet(file.path(previous, "chemistry_sites.parquet")))
assignments <- readRDS(file.path(folder, "chemistry_membership.rds"))
pilot <- c("W_ctrl_3139", "W_ctrl_3200", "W_mut_3391", "W_mut_3201")
pairs <- list(matched_1 = c(1, 3), matched_2 = c(2, 4), cross_1 = c(1, 4),
              cross_2 = c(2, 3), all_four = 1:4)
em <- grep("^(ctrl|mut)_[FM][12]_[pm]_n$", names(sites), value = TRUE)
stopifnot(length(em) == 16L)
stats <- list()
for (experiment in names(assignments)) {
    design <- assignments[[experiment]]
    first <- design[[1]]$label
    if (first$assay == "EM") {
        member <- if (first$panel == "random") sites$background else sites$tail
        enough <- rowSums(as.matrix(sites[, ..em]) >= first$minimum, na.rm = TRUE) == 16L
        qualified <- member & enough
    } else {
        ids <- pilot[pairs[[first$samples]]]
        plus <- as.matrix(sites[, paste0(ids, "_p_n"), with = FALSE])
        minus <- as.matrix(sites[, paste0(ids, "_m_n"), with = FALSE])
        observed <- if (first$panel == "dyad") {
            rowSums((plus + minus) > 0) == length(ids)
        } else {
            rowSums(plus > 0) == length(ids) | rowSums(minus > 0) == length(ids)
        }
        qualified <- sites$pilot & observed
    }
    for (key in names(design)) {
        assignment <- design[[key]]
        label <- assignment$label
        score <- label$ranking
        high <- sites[[paste0(score, "_tail")]] > 0
        low <- sites[[paste0(score, "_tail")]] < 0
        top <- sites[[paste0(score, "_q")]] == 5
        use <- qualified & (top == (label$group == "top"))
        if (label$weight == "paired_genes") {
            paired <- unique(sites$gene[use & low])
            use <- use & sites$gene %in% paired & sites$gene %in% unique(sites$gene[use & high])
        }
        a <- which(use & high)
        b <- which(use & low)
        stopifnot(identical(a, assignment$high), identical(b, assignment$low))
        stats[[paste(experiment, key)]] <- cbind(label, matched_high = length(a), matched_low = length(b))
    }
}
write_precise(rbindlist(stats), "verification/contacts/38j4_membership.tsv")
write_comparisons(checks, "38j4_assays.tsv")
