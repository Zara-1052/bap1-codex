# 11_workbooks/section_11a_releases.R
# Which RNA comparisons were released, and are the two early cohorts identical?
# Unit    A row label in an Output sheet, with one normalized count per library
# Inputs  Four original Excel files, STAR geneInfo, and the 10e candidate list
# Outputs 11_workbooks/tables/*_genes.tsv, audits and recovered integer grids
# From research/R in mariner_env run   Rscript 11_workbooks/section_11a_releases.R

suppressPackageStartupMessages(library(readxl))
repos <- "/data2/codex/repos"
lab <- "/data2/rs_256"
out <- "11_workbooks/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sources <- c(
  adult = file.path(repos,"mariner_hi-c/tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"),
  p12_tads = file.path(repos,"mariner_hi-c/tads/young_timepoint_rna-seq-Bap1Math1paired_ctrl_mut_Results.xlsx"),
  p12_early_modality = file.path(repos,"early-modality/data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx"),
  young_vs_adult_ctrl = file.path(lab,"hic/cool/cooltools/mark_saddle/rnaseq_ref/Bap1Math1paired_adult_young_Results.xlsx"))
targets <- read.delim("10_rna/tables/candidate_gene_list.tsv")$gene_symbol
write_tsv <- function(x, label) {
  path <- file.path(out, paste0(label, ".tsv"))
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  cat(sprintf("%s   %d rows\n", path, nrow(x)))
}

# 11a.1  Inspect the adult release before interpreting fold changes
# The first column is named ensembl_gene_id but includes symbols. Keep the
# original string. A later section adjudicates conflicting annotations.
star <- read.delim(file.path(lab, "rnaseq/mouse/index/geneInfo.tab"),
                   header = FALSE, skip = 1, col.names = c("id","symbol","biotype"))
stopifnot(!anyDuplicated(star$id))
unique_names <- star[!duplicated(star$symbol) & !duplicated(star$symbol, fromLast = TRUE), ]
write_tsv(star, "gencode_vM10_gene_annotation")
read_release <- function(path) {
  sheet <- as.data.frame(read_excel(path, sheet = "Output"))
  stopifnot(identical(names(sheet)[1:7], c("ensembl_gene_id","baseMean","log2FoldChange",
                                          "lfcSE","stat","pvalue","padj")),
            !anyNA(sheet[[1]]), !anyDuplicated(sheet[[1]]))
  names(sheet)[1] <- "gene_symbol"
  sheet
}
adult <- read_release(sources[["adult"]])
print(adult[adult$gene_symbol %in% c("Bap1","Tet1","Tet2","Tet3"), ])
cat("Candidate labels absent from adult release\n")
print(setdiff(targets, adult$gene_symbol))

# 11a.2  Test which genotype or age the numerator describes
# Use the direction implied by the sample counts as an independent check.
# In the control-only age contrast the numerator is young, so its sign
# points in the opposite direction to the 10d adult-minus-early coefficient.
releases <- list(adult = adult, p12_tads = read_release(sources[["p12_tads"]]),
                 p12_early_modality = read_release(sources[["p12_early_modality"]]),
                 young_vs_adult_ctrl = read_release(sources[["young_vs_adult_ctrl"]]))
audits <- candidate_results <- candidate_counts <- list()
for (label in names(releases)) {
  x <- releases[[label]]
  libraries <- names(x)[-(1:7)]
  if (label == "young_vs_adult_ctrl") {
    numerator <- grep("ctrl_young", libraries, value = TRUE)
    denominator <- grep("ctrl_adult", libraries, value = TRUE)
  } else {
    numerator <- grep("mut", libraries, value = TRUE)
    denominator <- grep("ctrl", libraries, value = TRUE)
  }
  stopifnot(setequal(c(numerator, denominator), libraries),
            !length(intersect(numerator, denominator)))
  n <- rowMeans(x[numerator])
  d <- rowMeans(x[denominator])
  error <- abs(rowMeans(x[libraries]) - x$baseMean)
  positive <- n > 0 & d > 0 & is.finite(x$log2FoldChange)
  observed_ratio <- log2(n[positive] / d[positive])
  informative <- positive & abs(x$log2FoldChange) > .25
  concordant <- sign(x$log2FoldChange[informative]) == sign(n[informative] - d[informative])
  called <- !is.na(x$padj) & x$padj < .05
  audits[[label]] <- data.frame(
    contrast = label, source = sources[[label]], n_features = nrow(x),
    n_numerator = length(numerator), n_denominator = length(denominator),
    numerator_samples = paste(numerator, collapse = ","),
    denominator_samples = paste(denominator, collapse = ","),
    max_abs_basemean_error = max(error, na.rm = TRUE),
    median_abs_basemean_error = median(error, na.rm = TRUE),
    n_positive_both = sum(positive),
    cor_effect_vs_mean_ratio = cor(observed_ratio, x$log2FoldChange[positive]),
    n_direction_eligible = sum(informative), n_matching_direction = sum(concordant),
    n_bh_significant_up = sum(called & x$log2FoldChange > 0, na.rm = TRUE),
    n_bh_significant_down = sum(called & x$log2FoldChange < 0, na.rm = TRUE),
    n_bh_significant_up_1.5fold = sum(called & x$log2FoldChange > log2(1.5), na.rm = TRUE),
    n_bh_significant_down_1.5fold = sum(called & x$log2FoldChange < -log2(1.5), na.rm = TRUE))
  x$gencode_vM10_gene_id_from_symbol <- unique_names$id[match(x$gene_symbol, unique_names$symbol)]
  x$mean_numerator <- n
  x$mean_denominator <- d
  x$ci95_low_log2 <- x$log2FoldChange - qnorm(.975) * x$lfcSE
  x$ci95_high_log2 <- x$log2FoldChange + qnorm(.975) * x$lfcSE
  write_tsv(x, paste0(label, "_genes"))
  # An absent candidate is a row with a missing estimate and a presence flag.
  cols <- c("gene_symbol","gencode_vM10_gene_id_from_symbol",names(x)[2:7],
            "mean_numerator","mean_denominator","ci95_low_log2","ci95_high_log2")
  listed <- x[match(targets, x$gene_symbol), cols]
  listed$present_in_output <- !is.na(listed$gene_symbol)
  listed$gene_symbol <- targets
  listed$contrast <- label
  candidate_results[[label]] <- listed
  rows <- x[x$gene_symbol %in% targets, ]
  candidate_counts[[label]] <- do.call(rbind, lapply(libraries, function(sample) {
    data.frame(contrast = label, gene_symbol = rows$gene_symbol, sample,
               condition = if (sample %in% numerator) "numerator" else "denominator",
               workbook_normalized_count = rows[[sample]])
  }))
}
summary <- do.call(rbind, audits)
print(summary[c("n_features","n_direction_eligible","n_matching_direction")])
write_tsv(summary, "workbook_audit")
write_tsv(do.call(rbind, candidate_results), "workbook_candidates")
write_tsv(do.call(rbind, candidate_counts), "workbook_candidate_sample_counts")

# 11a.3  Which early columns can be aligned directly?
# If a shared library is rescaled only by a new size factor, then the ratio
# across all positive counts will be constant and the zero pattern identical.
early_a <- releases$p12_tads
early_b <- releases$p12_early_modality
shared <- intersect(early_a$gene_symbol, early_b$gene_symbol)
a <- early_a[match(shared, early_a$gene_symbol), ]
b <- early_b[match(shared, early_b$gene_symbol), ]
names(a) <- sub("^young_", "", names(a))
names(b) <- sub("_P12$", "", names(b))
a_samples <- grep("ctrl|mut", names(a), value = TRUE)
b_samples <- grep("ctrl|mut", names(b), value = TRUE)
print(list(tads_only = setdiff(a_samples,b_samples), alternate_only = setdiff(b_samples,a_samples)))
shared_ratios <- do.call(rbind, lapply(intersect(a_samples,b_samples), function(id) {
  x <- a[[id]]
  y <- b[[id]]
  mask <- x > 0 & y > 0
  ratio <- y[mask] / x[mask]
  data.frame(sample = id, n_nonzero_both = length(ratio), median_ratio_earlymod_vs_tads = median(ratio),
             min_ratio = min(ratio), max_ratio = max(ratio), cor_raw = cor(x,y),
             zero_pattern_identical = all((x == 0) == (y == 0)))
}))
print(shared_ratios)
write_tsv(shared_ratios, "p12_shared_library_audit")
write_tsv(data.frame(gene_symbol = shared, tads_log2fc = a$log2FoldChange, tads_padj = a$padj,
                     earlymod_log2fc = b$log2FoldChange, earlymod_padj = b$padj),
          "p12_workbook_gene_comparison")

# 11a.4  Recover the integer grid on visible rows only
# The smallest positive count is a candidate step. Check the entire column
# against integer multiples before rounding. Hidden genes remain unavailable.
# Read the TSV back, matching the precision available to the original audit.
grid_audits <- grids <- list()
for (label in names(releases)) {
  sheet <- read.delim(file.path(out, paste0(label, "_genes.tsv")))
  grid <- sheet[c("gene_symbol", grep("ctrl|mut", names(sheet), value = TRUE))]
  for (sample in names(grid)[-1]) {
    normalized <- grid[[sample]]
    step <- min(normalized[normalized > 0])
    scaled <- normalized / step
    residual <- abs(scaled - round(scaled))
    if (max(residual) >= 1e-6) {
      print(grid[which.max(residual), c("gene_symbol", sample)])
      stop("Unresolved integer count grid in ", label)
    }
    grid[[sample]] <- round(scaled)
    grid_audits[[length(grid_audits) + 1L]] <- data.frame(
      contrast = label, sample, n_reported = nrow(grid), n_step = sum(abs(normalized - step) < 1e-8),
      min_positive = step, inferred_size_factor = 1 / step, max_integer_residual = max(residual))
  }
  grids[[label]] <- grid
  write_tsv(grid, paste0(label, "_inferred_integer_counts"))
}
write_tsv(do.call(rbind, grid_audits), "workbook_inferred_size_factors")

# 11a.5  Compare every shared gene and sample across the releases
names(grids$p12_tads) <- sub("^young_", "", names(grids$p12_tads))
names(grids$p12_early_modality) <- sub("_P12$", "", names(grids$p12_early_modality))
age <- grids$young_vs_adult_ctrl
young <- age[c("gene_symbol", grep("young", names(age), value = TRUE))]
names(young) <- sub("ctrl_young", "ctrl_", names(young))
late <- age[c("gene_symbol", grep("adult", names(age), value = TRUE))]
names(late) <- sub("ctrl_adult", "ctrl", names(late))
grid_comparison <- function(left, right, comparison) {
  genes <- intersect(left$gene_symbol, right$gene_symbol)
  libraries <- setdiff(intersect(names(left), names(right)), "gene_symbol")
  x <- as.matrix(left[match(genes, left$gene_symbol), libraries, drop = FALSE])
  y <- as.matrix(right[match(genes, right$gene_symbol), libraries, drop = FALSE])
  data.frame(comparison, shared_genes = length(genes), shared_samples = length(libraries),
             n_values = length(x), n_identical = sum(x == y), max_abs_difference = max(abs(x-y)))
}
grid_overlap <- rbind(
  grid_comparison(grids$p12_tads, grids$p12_early_modality, "early_versions"),
  grid_comparison(grids$p12_tads, young, "young_tads_vs_age"),
  grid_comparison(grids$p12_early_modality, young, "young_earlymod_vs_age"),
  grid_comparison(grids$adult, late, "adult_genotype_vs_age"))
print(grid_overlap)
write_tsv(grid_overlap, "workbook_inferred_integer_overlap")
sessionInfo()
