# Rscript verification/contacts/check_31fgh.R
# Check the entire population, alternatives and uncertainty estimates.
# Use 1e-9 for panel_effect aggregate errors. The original geometry results
# were exported with %.10g or %.12g, so their relative errors are bounded
# by 5.01e-10 and 5.01e-12. Hit and assignment fields compare exactly.
source("verification/contacts/compare.R")
source("shared/formats.R")
folder <- "31_panels/tables"
audit <- "../reviews/audit_contacts"
paper <- "../paper"
counts <- c("archived_hits", "archived_n", "hits", "n", "comparison_hits", "comparison_n",
            "matched_hits", "matched_n", "other_hits", "others", "n_other", "duplicated_geometry")
checks <- list()
checks[["criteria"]] <- check_columns(fread(file.path(folder, "criteria.tsv")), fread(file.path(audit, "tested/criteria.tsv")),
        "DiffBind selection", c("query", "unit"))
tests <- fread(file.path(folder, "tested_effects.tsv"))
prior <- fread(file.path(audit, "tested/effects.tsv"))
checks[["tests"]] <- check_columns(tests, prior, "early adult tested-set alternatives",
    c("query", "target", "unit"), fields = setdiff(names(prior), c("label_p", "label_q")),
    tolerance = 1e-9, exact = counts)
# The hypergeometric tails use independent R and SciPy implementations.
# Retain subnormal values. Compare them relatively whenever representable.
checks[["labels"]] <- check_columns(tests, prior, "conditional two-sided tails",
    c("query", "target", "unit"), fields = c("label_p", "label_q"),
    tolerance = 1e-319, relative = 1e-7)
checks[["domains"]] <- check_columns(fread(file.path(folder, "domain_effects.tsv")),
    fread(file.path(audit, "domain_checks/domains.tsv")), "whole-TAD and compartment models",
    c("query", "target", "method"), tolerance = 1e-9, exact = counts)
members <- fread(file.path(folder, "adult_members.tsv.gz"), na.strings = c("", "NA"))
old <- fread(file.path(audit, "replacement/membership.tsv.gz"), na.strings = c("", "NA"))
checks[["sites"]] <- check_columns(members, old, "all eligible and intersected intervals",
    c("assay", "chrom", "start", "end"))
for (table in c("estimates", "alternatives")) {
    current <- fread(file.path(folder, paste0("adult_", table, ".tsv")))
    reference <- fread(file.path(audit, "replacement", paste0(table, ".tsv")))
    checks[[table]] <- check_columns(current, reference, paste("adult", table), c("query", "target", "spec"),
                                    tolerance = 1e-9, exact = counts)
}

# Reconstruct every 2 by 2 table from the fresh membership flags a second way.
z <- fread(file.path(folder, "adult_estimates.tsv"))
recount <- list()
for (i in seq_len(nrow(z))) {
    cell <- z[i]
    query <- strsplit(cell$query, "_", fixed = TRUE)[[1L]]
    d <- members[members$assay == query[1]]
    a <- factor(d[[query[2]]], levels = c(TRUE, FALSE))
    b <- factor(d[[paste0("hit_", cell$target)]], levels = c(TRUE, FALSE))
    tab <- table(a, b)
    odds <- log2(tab + .5)
    recount[[i]] <- data.table(panel = cell$panel, query = cell$query, target = cell$target,
        n = sum(tab[1, ]), hits = tab[1, 1], others = sum(tab[2, ]), other_hits = tab[2, 1],
        log2OR = sum(diag(odds)) - odds[1, 2] - odds[2, 1])
}
recount <- rbindlist(recount)
fwrite(recount, "verification/contacts/31g_recount.tsv", sep = "\t")
checks[["recount"]] <- check_columns(recount, fread("../reviews/final/panel_recount.tsv"),
    "independent contingency tables", c("query", "target"), tolerance = 1e-10, exact = counts)
d <- fread(file.path(folder, "loop_associations.tsv"))
checks[["alternative loops"]] <- check_columns(d[!rule %in% c("old_choice_bed", "lab")],
    fread(file.path(audit, "loops/associations.tsv")), "position sensitivity",
    c("rule", "query", "target"), tolerance = 1e-9, exact = counts)

geometry <- fread(file.path(folder, "peak_geometry.tsv"))
checks[["geometry"]] <- check_columns(geometry, fread(file.path(paper, "evidence/peak_geometry.tsv")),
    "paper workbook and complete tests", c("query", "target", "shape", "source"),
    tolerance = 1e-13, relative = 5.01e-10, exact = counts)
checks[["widths"]] <- check_columns(fread(file.path(folder, "widths.tsv")), fread(file.path(paper, "fullpeaks/widths.tsv")),
    "untouched peak widths", c("stage", "assay"))
for (item in c("effects", "compared_with_cap")) {
    name <- if (item == "effects") "full_effects.tsv" else "compared_with_cap.tsv"
    values <- fread(file.path(folder, name))
    if (item == "compared_with_cap") {
        # The historical join read the adult cap column from a %.10g
        # intermediate before writing the %.12g comparison. Check both
        # the unrounded in-memory comparison and that historical round trip.
        full_precision <- values[stage == "adult", .(query, target, cap_log2OR)]
        published <- fread(file.path(paper, "evidence/peak_geometry.tsv"))[
            source == "paper" & shape == "cap", .(query, target, cap_log2OR = log2OR)]
        checks[["cap precision"]] <- check_columns(full_precision, published,
            "adult intermediate cap width", c("query", "target"), relative = 5.01e-10, tolerance = 1e-13)
        values[stage == "adult", cap_log2OR := as.numeric(sprintf("%.10g", cap_log2OR))]
    }
    checks[[item]] <- check_columns(values,
        fread(file.path(paper, "fullpeaks", paste0(item, ".tsv"))),
        paste("full geometry", item), c("stage", "rule", "query", "target"),
        tolerance = 1e-13, relative = 5.01e-12, exact = counts)
}
b <- fread(file.path(folder, "full_members.tsv.gz"), na.strings = c("", "NA"))
ref <- as.data.table(read_parquet(file.path(paper, "fullpeaks/membership.parquet")))
# pyarrow may return a list of logical scalars and NULL for columns
# unmeasured at one age. Decode those NULL values as missing, never FALSE.
for (name in names(ref)[vapply(ref, is.list, logical(1))]) {
    column <- ref[[name]]
    absent <- lengths(column) == 0L
    logical_values <- rep(NA, length(column))
    logical_values[!absent] <- unlist(column[!absent], use.names = FALSE)
    set(ref, j = name, value = logical_values)
}
checks[["full membership"]] <- check_columns(b, ref, "full width inclusion and every overlap flag",
    c("stage", "assay", "chrom", "start", "end"))
write_comparisons(checks, "31fgh_tested_populations.tsv")
