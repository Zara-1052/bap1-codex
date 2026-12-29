# 13_cell_state/marker_counts.R
# Resolve a source-specific count matrix and its matched animal metadata.
# See 13a for an example with the early granule panel.

# Return counts with unique conventional names and one metadata record per
# count column. The alternate historical mutant has no established age.
marker_libraries <- function(label, rna, workbooks) {
  metadata <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
  salmon <- startsWith(label,"salmon_")
  if (salmon) {
    x <- read.delim(file.path(rna,paste0(label,"_unadjusted_normalized_counts.tsv")))
    annotation <- read.delim(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv"))
    x$gene_symbol <- annotation$gene_symbol[match(x$gene_id,annotation$gene_id)]
    columns <- grep("^SRR",names(x),value = TRUE)
    m <- metadata[match(columns,metadata$accession), ]
  } else if (label == "adult_te") {
    x <- read.delim(file.path(rna,"adult_te_genes.tsv"))
    columns <- grep("^normalized_",names(x),value = TRUE)
    m <- metadata[match(sub("^normalized_","",columns),metadata$public_name), ]
  } else {
    x <- read.delim(file.path(workbooks,paste0(label,"_genes.tsv")))
    columns <- grep("ctrl|mut",names(x),value = TRUE)
    if (label == "adult") {
      key <- read.delim(file.path(workbooks,"adult_workbook_te_library_matches.tsv"))
      m <- key[match(columns,key$workbook_sample), ]
    } else {
      evidence <- read.delim(file.path(workbooks,"workbook_sex_rna_checks.tsv"))
      key <- evidence[evidence$source == label, ]
      m <- key[match(columns,key$workbook_sample), ]
      stopifnot(identical(m$workbook_sample, columns))
      m$condition <- ifelse(grepl("mut",columns),"mut","ctrl")
      m$sex <- m$rna_inferred_sex
      if (label == "p12_tads" && all(m$sex_matches_proposed_metadata)) {
        m$age_days <- m$metadata_age_days
        m$public_name <- m$proposed_public_name
      }
    }
  }
  repeated <- duplicated(x$gene_symbol) | duplicated(x$gene_symbol,fromLast = TRUE)
  removed <- x$gene_symbol[repeated | is.na(x$gene_symbol)]
  x <- x[!repeated & !is.na(x$gene_symbol), ]
  counts <- as.matrix(x[,columns])
  rownames(counts) <- x$gene_symbol
  stopifnot(!anyDuplicated(columns),!anyNA(m$condition),!anyNA(m$sex))
  m$sample <- columns
  m$condition <- factor(tolower(m$condition),levels = c("ctrl","mut"))
  m$sex <- factor(m$sex)
  if ("age_days" %in% names(m)) m$age <- factor(m$age_days)
  if (label %in% c("adult","adult_te","salmon_adult")) {
    m$stratum <- interaction(m$age,m$sex,m$birth_date,m$collection_date,drop = TRUE)
  }
  list(counts = counts, metadata = m, excluded_names = removed)
}

# Keep all marker rows for the eligibility audit. A score requires a finite
# count in every library, mean >=10 and at least half the libraries positive.
marker_panel <- function(counts, genes) {
  x <- counts[match(genes,rownames(counts)), , drop = FALSE]
  rownames(x) <- genes
  eligible <- rowSums(!is.finite(x)) == 0 & rowMeans(x) >= 10 & rowMeans(x > 0) >= .5
  logs <- log2(x[eligible, , drop = FALSE] + 1)
  centered <- logs - rowMeans(logs)
  list(counts = x, eligible = eligible, used = genes[eligible], centered = centered,
       score = colMeans(centered))
}

# Fit the mutant minus control coefficient with an ordinary t interval.
marker_effect <- function(fit) {
  est <- summary(fit)$coefficients["conditionmut", ]
  ci <- confint(fit,"conditionmut")
  data.frame(log2_effect = unname(est[1]),se = unname(est[2]),pvalue = unname(est[4]),
             ci95_low = ci[1],ci95_high = ci[2],residual_df = fit$df.residual)
}
