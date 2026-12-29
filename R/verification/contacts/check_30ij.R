# Rscript verification/contacts/check_30ij.R
# Exact interval and class membership, all printed counts, 1e-11 absolute
# for signed fold changes and Spearman correlations, 1e-10 for resampled
# ranges. Fisher P values compared with 1e-9 relative precision on tiny tails.
source("verification/contacts/compare.R")
source("31_panels/panel_intervals.R")
folder <- "30_loops/tables"
prior <- "../reviews/audit_contacts/loops"
anchor <- "../reviews/audit_contacts/anchor_checks"
lab <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "hic/cool/paper/Figure2_active_cis_loops")
released <- file.path(lab, "results")
arms <- fread(file.path(folder, "panelC.tsv"))
pairs <- fread(file.path(folder, "panelF.tsv"))
g <- fread(file.path(folder, "membership.tsv.gz"))
checks <- list()
checks[["categories"]] <- check_columns(g[rule == "historical"], fread(file.path(prior, "category_membership.tsv.gz")),
    "old panel memberships", "loop_id")
checks[["arms"]] <- check_columns(arms[rule == "historical"], fread(file.path(prior, "panelC.tsv")),
    "old panel 2C", c("class", "direction"))
checks[["fates"]] <- check_columns(pairs[rule == "historical"], fread(file.path(prior, "panelF.tsv")),
    "old panel 2F", "class")
names_kept <- c("finest", "historical", "singleton", "cluster")
effects <- fread(file.path(folder, "classes.tsv"))[rule %in% names_kept]
checks[["associations"]] <- check_columns(effects, fread(file.path(prior, "classes.tsv")),
    "paired anchor direction", c("rule", "category", "direction"), tolerance = 1e-10,
    exact = c("n", "hits", "comparison_n", "comparison_hits"))
live <- fread(file.path(released, "F2C_anchor_type_composition.csv"))
setnames(live, 1L, "class")
composition <- dcast(arms[rule == "lab"], class ~ direction, value.var = "percent")
checks[["current C"]] <- check_columns(composition, live, "current panel 2C", "class", tolerance = 1e-11)
current <- pairs[rule == "lab", .(loop_class = class, n = loops, pct_lost = 100 * lost / loops,
    pct_invariant = 100 * below_cutoff / loops, pct_gained = 100 * gained / loops, OR_lost, fisher_p)]
revised <- fread(file.path(released, "F2F_loop_fate_by_class.csv"))
checks[["current F"]] <- check_columns(current, revised, "current panel 2F", "loop_class",
    relative = 1e-9, exact = "n")
# Reconstruct the numbers visible in both copies. Original PDFs have been
# replaced, so the previous version uses its retained pdftotext transcript.
former <- readLines(file.path(prior, "classes_source.txt"))
former <- former[seq(grep("^Rendered PDF", former) + 1L, length(former))]
for (selection in c("historical", "lab")) {
    panel_text <- function(stem) {
        if (selection == "historical") return(former)
        system2("pdftotext", c("-layout", file.path(lab, "figures", paste0(stem, ".pdf")), "-"), stdout = TRUE)
    }
    c_text <- panel_text("F2C_anchor_type_composition")
    for (set in c("invariant", "up", "down")) {
        sub <- arms[rule == selection & direction == set]
        sub <- sub[match(live$class, class)]
        row <- grep(paste0(set, " (n=", sub$loops[1L], ")"), c_text, value = TRUE, fixed = TRUE)
        stopifnot(length(row) == 1L)
        observed <- scan(text = sub(".*\\)", "", row), what = numeric(), quiet = TRUE)
        stopifnot(identical(observed, round(sub$percent[sub$percent >= 6])))
    }
    f_text <- paste(panel_text("F2F_loop_fate_by_class"), collapse = " ")
    displayed <- regmatches(f_text, gregexpr("[0-9]+%", f_text))[[1L]]
    sizes <- regmatches(f_text, gregexpr("n=[0-9]+", f_text))[[1L]]
    f <- pairs[rule == selection]
    expected <- unlist(f[, .(100 * lost / loops, 100 * gained / loops, 100 * below_cutoff / loops)], use.names = FALSE)
    stopifnot(all(as.numeric(sub("n=", "", tail(sizes, 5L))) == f$loops),
              identical(sort(as.numeric(sub("%", "", displayed))), sort(round(expected[expected >= 4]))))
    cat("Verified displayed arm and class labels for", selection, "\n")
}
a <- fread(file.path(folder, "ac_assignments.tsv.gz"))
key <- c("loop_id", "chrom", "start", "end")
checks[["assigned"]] <- check_columns(a[rule == "historical"], fread(file.path(anchor, "assignments.tsv.gz")),
    "old H3K27ac assignment", key, tolerance = 1e-11)
now <- fread(file.path(released, "F2K_k27ac_contact_bins.csv"))
checks[["now"]] <- check_columns(a[rule == "lab"][, k27ac_fold := live], now,
    "current H3K27ac assignment", key, fields = c("logFC", "direction", "k27ac_fold"), tolerance = 1e-11)
correlations <- fread(file.path(folder, "ac_correlations.tsv"))
checks[["peak rule"]] <- check_columns(correlations[rule == "historical" & peak_rule != "live" & unit != "anchor_single_copy"],
    fread(file.path(anchor, "correlations.tsv")), "H3K27ac peak rule", c("peak_rule", "unit"),
    tolerance = 1e-11, exact = "n")
checks[["loop rule"]] <- check_columns(correlations[rule %in% names_kept & peak_rule == "full_bed" & unit != "anchor_single_copy"],
    fread(file.path(prior, "correlations.tsv")), "H3K27ac position rule", c("rule", "unit"),
    tolerance = 1e-11, exact = "n")
write_comparisons(checks, "30ij_class_and_acetylation.tsv")
