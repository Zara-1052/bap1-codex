# 32_promoters/abc_loci.R
# Gene and candidate activities before any ABC contact threshold.
source("32_promoters/contact_intervals.R")
source("shared/decimal_input.R")
candidate_table <- function(directory, genotype, kind) {
    path <- file.path(directory, paste0(genotype, "_cerebellum"), "Neighborhoods", paste0(kind, "List.txt"))
    header <- names(fread(path, nrows = 0L, sep = "\t"))
    fields <- c("chr", "start", "end")
    fields <- c(fields, if (kind == "Gene") c("name", "strand", "tss", "Ensembl_ID", "gene_type") else "class")
    replicates <- grep("^H3K27ac[.]sorted_.*[.]RPM$", header, value = TRUE)
    expected <- paste0(if (genotype == "WT") "Ctrl" else "Mut", 1:5, "_")
    stopifnot(length(replicates) == 5L, all(mapply(grepl, expected, replicates, fixed = TRUE)))
    activity <- c("ATAC.RPM" = "atac", "H3K27ac.RPM" = "ac", setNames(paste0("ac", 1:5), replicates))
    names <- if (kind == "Gene") {
        c(activity, setNames(paste0("tss_", activity), paste0(names(activity), ".TSS1Kb")),
          PromoterActivityQuantile = "quant", Expression = "expression")
    } else c(activity, activity_base = "act", activity_base_no_qnorm = "noq")
    # Preserve the decimal exchange, column order and empty Expression field.
    x <- as.data.table(tsv_decimal(path, c(fields, names(names))))
    setnames(x, names(names), unname(names))
    for (prefix in if (kind == "Gene") c("", "tss_") else "") {
        individual <- paste0(prefix, "ac", 1:5)
        mean_signal <- rowMeans(x[, ..individual])
        current <- x[[paste0(prefix, "ac")]]
        stopifnot(all(abs(mean_signal - current) <= 1.1e-6 + 1e-6 * abs(current)))
    }
    if (kind == "Gene") {
        stopifnot(all(is.na(x$expression)), !anyDuplicated(x$name), !anyDuplicated(x$Ensembl_ID),
                  all(x$tss == ifelse(x$strand == "+", x$start, x$end)))
        x[, expression := NULL]
    } else {
        value <- sqrt(x$ac * x$atac)
        cat(genotype, "maximum activity discrepancy using six-digit RPM", max(abs(value - x$act)), "\n")
        stopifnot(all(abs(value - x$act) <= 5e-5 + 1e-4 * abs(x$act)), all(x$act == x$noq),
                  !anyDuplicated(x, by = c("chr", "start", "end")))
        x[, noq := NULL]
    }
    stopifnot(!anyNA(x))
    list(table = x, key = fields)
}
matched_candidates <- function(control, mutant) {
    key <- control$key
    stopifnot(identical(key, mutant$key))
    wt <- control$table
    ko <- mutant$table
    missing <- rbindlist(list(wt = wt[!ko, on = key], ko = ko[!wt, on = key]), idcol = "only")
    if (nrow(missing)) { print(missing[1]); stop("Unpaired candidate") }
    joint <- merge(wt, ko, by = key, all = TRUE, suffixes = c("_wt", "_ko"))
    stopifnot(!anyNA(joint), nrow(joint) == nrow(wt), nrow(wt) == nrow(ko))
    setnames(joint, "chr", "chrom")
    joint
}

# Keep the released symbol and all expression columns. These are the
# two original Output tables whose distinct RNA releases chapter 11 tests.
workbook_expression <- function(path, age) {
    d <- as.data.table(readxl::read_xlsx(path, sheet = "Output"))
    stopifnot(!anyNA(d$ensembl_gene_id), !anyDuplicated(d$ensembl_gene_id))
    ctrl <- grep("ctrl", names(d), value = TRUE)
    mut <- grep("mut", names(d), value = TRUE)
    stopifnot(length(ctrl) == length(mut), length(ctrl) == if (age == "adult") 7L else 5L)
    d[, lib_delta := log2((rowMeans(.SD[, mut, with = FALSE]) + 1) /
                         (rowMeans(.SD[, ctrl, with = FALSE]) + 1))]
    r <- cor(d$lib_delta, d$log2FoldChange, use = "complete.obs")
    cat(age, nrow(d), "released genes, fold vs normalized mean correlation", r, "\n")
    stopifnot(r > .9)
    setnames(d, c("ensembl_gene_id", "baseMean", "log2FoldChange", "lfcSE"), c("name","mean","lfc","se"))
    labels <- setdiff(names(d), "name")
    setnames(d, labels, paste(age, labels, sep = "_"))
    d
}
