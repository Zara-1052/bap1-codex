# Rscript verification/contacts/check_38o_members.R
# Independently derive every reported opportunity from the archived
# float32 or full-precision values and compare *indices*, including ties.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../investigations/gene_contacts/results"
report <- list()
verify_ids <- function(tag, actual, expected) {
    if (!identical(as.integer(actual), as.integer(expected))) {
        print(head(setdiff(actual, expected)))
        print(head(setdiff(expected, actual)))
        stop("Different ordered membership in ", tag)
    }
    report[[tag]] <<- data.table(group = tag, n = length(actual), identical_ids = TRUE)
}
for (panel in c("grid", "peak")) {
    name <- if (panel == "grid") "triples.parquet" else "peak_contacts.parquet"
    positions <- as.data.table(read_parquet(file.path(ref, name)))
    if (panel == "peak") {
        members <- rep(TRUE, nrow(positions))
        for (part in c("anchor", "same", "other")) for (j in 8:15) {
            members <- members & positions[[paste0(part, "_M", j)]] + positions[[paste0(part, "_H", j)]] > 0
        }
        discarded <- fread(file.path(out, "partner_sets/peak_undefined.tsv"))
        verify_ids("peak undefined", discarded$original_row, which(!members))
        positions <- positions[members]
    }
    preference <- function(stage, side, assay, ids, gt = "ctrl") {
        columns <- paste(stage, gt, paste0("M", ids), assay, side, sep = "_")
        Reduce("+", positions[, ..columns]) / length(columns)
    }
    difference <- function(stage, assay, ids = 1:3) {
        a <- preference(stage, "same", assay, ids)
        b <- preference(stage, "other", assay, ids)
        ifelse(a + b == 0, 0, (a - b) / (a + b))
    }
    for (assay in c("ice_area", "raw_area", "ice_one", "raw_one")) {
        object <- readRDS(file.path(out, "partner_sets", paste0(panel, "_", assay, ".rds")))
        for (key in names(object$indices)) {
            parts <- strsplit(key, "/", fixed = TRUE)[[1]]
            age <- parts[1]
            condition <- parts[2]
            if (condition == "all") {
                expected <- rep(TRUE, nrow(positions))
            } else if (condition == "inside15") {
                expected <- positions$inside15
            } else {
                sign <- if (startsWith(condition, "same_")) 1 else -1
                tag <- sub("^[^_]+_", "", condition)
                v <- sign * difference(age, assay)
                if (startsWith(tag, "omit")) {
                    expected <- sign * difference(age, assay, setdiff(1:3, as.integer(sub("omit", "", tag)))) > 0
                } else if (tag == "3of3") {
                    expected <- Reduce("&", lapply(1:3, function(k) sign * difference(age, assay, k) > 0))
                } else if (tag == "repeat") {
                    expected <- v > 0 & sign * difference(if (age == "P13") "adult" else "P13", assay) > 0
                } else if (tag == "long") {
                    expected <- v > 0 & abs(positions$center - positions$same) >= 20L
                } else if (tag == "inside15") {
                    expected <- v > 0 & positions$inside15
                } else {
                    expected <- v > c("1" = 0, "1.5" = .2, "2" = 1/3)[tag]
                }
            }
            verify_ids(paste(panel, assay, key), object$indices[[key]], which(expected))
        }
    }
    primary <- readRDS(file.path(out, "repeat_choices", paste0(panel, ".rds")))
    a <- difference("P13", "ice_area")
    b <- difference("adult", "ice_area")
    levels <- c(-1.1, -1/3, -.2, 0, .2, 1/3, 1.1)
    expected <- list(all = rep(TRUE, length(a)), same = a > 0, other = a < 0, both_same = a > 0 & b > 0,
        both_other = a < 0 & b < 0, P13_same15 = a > .2, P13_other15 = a < -.2,
        both_same15 = a > .2 & b > .2, both_other15 = a < -.2 & b < -.2, adult_same = b > 0,
        adult_other = b < 0, adult_same15 = b > .2, adult_other15 = b < -.2)
    for (j in 0:5) expected[[paste0("range", j)]] <- cut(a, levels, labels = FALSE) == j + 1L
    stopifnot(setequal(names(expected), names(primary$masks)))
    for (key in names(expected)) verify_ids(paste(panel, key), which(primary$masks[[key]]), which(expected[[key]]))
}
positions <- as.data.table(read_parquet(file.path(ref, "shared_grid.parquet")))
selections <- readRDS(file.path(out, "mutant_sets.rds"))
for (cutoff in c(1, 1.5)) for (side in c("same", "other")) {
    label <- paste(side, sprintf("%.1f", cutoff), sep = "_")
    votes <- list()
    for (genotype in c("ctrl", "mut")) for (age in c("P13", "adult")) {
        a <- preference(age, "same", "ice_area", 1:3, genotype)
        b <- preference(age, "other", "ice_area", 1:3, genotype)
        votes[[paste(genotype, age, sep = "_")]] <- if (side == "same") a > cutoff * b else b > cutoff * a
    }
    orders <- c(votes, list(ctrl_both = votes$ctrl_P13 & votes$ctrl_adult,
        mut_both = votes$mut_P13 & votes$mut_adult, all_four = Reduce("&", votes)))
    for (key in names(orders)) verify_ids(paste("common", label, key), selections[[paste(label, key)]],
                                         positions$id[orders[[key]]])
}
fwrite(rbindlist(report), "verification/contacts/38o_membership.tsv", sep = "\t")
cat("All checked", length(report), "sets matched exact ordered indices\n")
