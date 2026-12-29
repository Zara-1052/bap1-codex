# 11_workbooks/section_11f_shared_changes.R
# Do different animals show RNA changes of the same sign and magnitude?
# Unit    Gene-specific mutant minus control contrast within a biological stratum
# Inputs  10a samples, 10d normalized RNA, 10f common genes, 11a-c matches, masks
# Outputs 11_workbooks/tables/{strata,cross_products,cross_strata,stratum_influence}.tsv
# From research/R in cleave run   Rscript 11_workbooks/section_11f_shared_changes.R

suppressPackageStartupMessages({library(GenomicRanges); library(dplyr)})
rna <- Sys.getenv("RNA_MODEL_DIR","10_rna/tables")
workbooks <- "11_workbooks/tables"
out <- if (rna == "10_rna/tables") workbooks else file.path(dirname(rna),"age")
dir.create(out,recursive = TRUE,showWarnings = FALSE)
fixed_family <- file.path(Sys.getenv("RNA_EQUAL_DIR","10_rna/equal_samples"),"common_counts.tsv")
mask_dir <- "/data2/codex/repos/mariner_hi-c"
autosomes <- paste0("chr",1:19)
read_table <- function(label, root = rna) {
  read.delim(file.path(root, paste0(label, ".tsv")), quote = "", check.names = FALSE)
}
write_tsv <- function(x, name) {
  readr::write_tsv(x, file.path(out, paste0(name, ".tsv")), num_threads = 1, na = "")
  cat(sprintf("%s   %d rows\n", name, nrow(x)))
}

# 11f.1  Distinct groups require both genotypes at matching age and sex
# P11 females lack a control. Keep the group in the audit rather than
# borrowing an animal at another age. Four variables define a stratum.
samples <- read_table("public_rnaseq_biology","10_rna/tables")
strata <- samples %>%
  group_by(stage, age_days, sex, birth_date, collection_date) %>%
  summarise(group = paste0("P",first(age_days),"_",first(sex)),
            used = all(c("ctrl","mut") %in% condition),
            control = paste(accession[condition == "ctrl"], collapse = ","),
            mutant = paste(accession[condition == "mut"], collapse = ","), .groups = "drop") %>%
  arrange(match(stage,c("p12","adult")),age_days,sex) %>%
  select(stage,group,used,control,mutant,age_days,sex,birth_date,collection_date)
print(strata)
write_tsv(strata,"strata")
groups <- filter(strata, used)
early <- which(groups$stage == "p12")
adult <- which(groups$stage == "adult")
stopifnot(length(early) == 3L, length(adult) == 5L, !anyDuplicated(groups$group))

# 11f.2  Define gene sets independently of the sign of the change
counts <- read_table("salmon_all_estimated_gene_fragments")
annotation <- read_table("gencode_vM10_genes_bed_coordinates","10_rna/tables")
genes <- annotation[match(counts$gene_id, annotation$gene_id), ]
stopifnot(identical(names(counts)[-1], samples$accession), !anyDuplicated(counts$gene_id),
          identical(genes$gene_id, counts$gene_id))
spans <- GRanges(genes$chrom, IRanges(genes$start + 1L, genes$end))
bed_overlap <- function(path) {
  bed <- read.delim(file.path(mask_dir, path), header = FALSE)
  mask <- GRanges(bed[[1]], IRanges(bed[[2]] + 1L, bed[[3]]))
  overlapsAny(spans,mask,ignore.strand = TRUE)
}
base <- genes$chrom %in% autosomes
clean <- base & !bed_overlap("tads/cre_artifact_blacklist.bed") &
          !bed_overlap("abc/reference/mm10_merged_blacklist.bed")
mean_early <- rowMeans(counts[samples$accession[samples$stage == "p12"]])
mean_adult <- rowMeans(counts[samples$accession[samples$stage == "adult"]])
panels <- list()
for (threshold in c(10,20,50,100,500)) {
  measured <- mean_early >= threshold & mean_adult >= threshold
  panels[[paste0("genes",threshold)]] <- base & measured
  if (threshold == 50L) {
    panels$clean50 <- clean & measured
    panels$protein50 <- clean & measured & genes$biotype == "protein_coding"
  }
}
stopifnot(setequal(genes$gene_id[panels$genes50], read.delim(fixed_family)$gene_id))
write_tsv(data.frame(gene_id = genes$gene_id, mean_early, mean_adult, panels), "cross_product_panels")

# 11f.3  Build gene-specific genotype differences for the normalized counts
# Use the full import at both ages. Repeat on TPM and on the historical
# workbook cohort, dropping genes unavailable in any library of that source.
align_to_genes <- function(table, key) {
  stopifnot(!anyDuplicated(key))
  as.matrix(table[match(genes$gene_id, key), , drop = FALSE])
}
early_norm <- read_table("salmon_p12_all_import_adjusted_normalized_counts")
adult_norm <- read_table("salmon_adult_adjusted_normalized_counts")
normalized <- cbind(align_to_genes(early_norm[-1],early_norm$gene_id),
                    align_to_genes(adult_norm[-1],adult_norm$gene_id))
tpm <- read_table("salmon_all_gene_tpm")
abundance <- align_to_genes(tpm[-1],tpm$gene_id)
map <- read_table("workbook_gene_label_annotation_updated_symbols",workbooks)
map <- filter(map, !is.na(vM10_gene_id))
map <- filter(map, !duplicated(vM10_gene_id), !duplicated(vM10_gene_id, fromLast = TRUE))
workbook_counts <- function(age) {
  sheet <- read_table(if (age == "p12") "p12_tads_genes" else "adult_genes", workbooks)
  matches <- read_table(paste0(age,"_workbook_salmon_library_matches"),workbooks)
  stopifnot(all(matches$mutual_best))
  labels <- if (age == "p12") paste0("young_",matches$old_sample) else matches$workbook_sample
  run_ids <- if (age == "p12") matches$accession else matches$expected_accession
  stopifnot(setequal(run_ids,samples$accession[samples$stage == age]))
  mapped <- map$vM10_gene_id[match(sheet$gene_symbol,map$original_workbook_label)]
  rows <- !is.na(mapped)
  x <- sheet[rows,labels]
  names(x) <- run_ids
  align_to_genes(x,mapped[rows])
}
workbook <- cbind(workbook_counts("p12"),workbook_counts("adult"))
measurements <- list(DESeq = normalized, TPM = abundance, workbook = workbook)
shifts <- c(DESeq = 1, TPM = .1, workbook = 1)

stratum_differences <- function(values, pseudocount) {
  log_expression <- log2(values + pseudocount)
  differences <- vapply(seq_len(nrow(groups)), function(i) {
    controls <- strsplit(groups$control[i], ",", fixed = TRUE)[[1]]
    mutants <- strsplit(groups$mutant[i], ",", fixed = TRUE)[[1]]
    rowMeans(log_expression[,mutants,drop = FALSE]) - rowMeans(log_expression[,controls,drop = FALSE])
  }, numeric(nrow(values)))
  colnames(differences) <- groups$group
  differences
}
example <- stratum_differences(normalized,1)
print(example[genes$gene_symbol %in% c("Dnmt1","Bap1"), , drop = FALSE])

# 11f.4  Multiply effects from different groups before averaging over genes
# A noisy estimate gets a positive contribution when squared. A product of
# estimates from two non-overlapping groups can be negative. It measures
# the agreement of their signed changes under this scaling.
mean_pair_product <- function(x) {
  pairs <- combn(ncol(x),2)
  rowMeans(x[,pairs[1, ], drop = FALSE] * x[,pairs[2, ], drop = FALSE])
}
products <- function(y, first, second) {
  e <- y[, first, drop = FALSE]
  a <- y[, second, drop = FALSE]
  p12_cross <- mean_pair_product(e)
  adult_cross <- mean_pair_product(a)
  shared <- rowMeans(e) * rowMeans(a)
  data.frame(p12_square = rowMeans(e^2), p12_cross,
             adult_square = rowMeans(a^2), adult_cross, shared,
             diff = adult_cross - p12_cross,
             interaction_energy = adult_cross + p12_cross - 2 * shared)
}
example_scores <- products(example[panels$genes50, ],early,adult)
print(colMeans(example_scores))

# The interval measures sensitivity to chromosome omission. The same
# biological groups remain in each of the 19 omission estimates.
genome_interval <- function(values, chrom) {
  center <- colMeans(values)
  omitted <- vapply(autosomes, function(one) colMeans(values[chrom != one, ]), center)
  half <- qt(.975, 18) * sqrt(18 * rowMeans((omitted - rowMeans(omitted))^2))
  data.frame(metric = names(center), mean = center, genome_lo = center - half, genome_hi = center + half)
}

# 11f.5  Change abundance, mask and scaling decisions separately
# Centering removes a shared genome-wide offset. Clipping limits unusually
# large gene-specific effects. Keep the same eight columns until omissions.
report <- comparisons <- omissions <- list()
for (source_name in names(measurements)) {
  matrix_at_source <- measurements[[source_name]][,samples$accession]
  available <- complete.cases(matrix_at_source)
  stopifnot(all(matrix_at_source[available, ] >= 0))
  delta <- stratum_differences(matrix_at_source, shifts[[source_name]])
  write_tsv(data.frame(gene_id = genes$gene_id, available, delta),
            paste0("stratum_changes_",source_name))
  for (panel_name in names(panels)) {
    take <- panels[[panel_name]] & available
    x <- delta[take, , drop = FALSE]
    stopifnot(nrow(x) > 300L)
    for (method in c("raw","centered","bounded")) {
      y <- switch(method, raw = x, centered = sweep(x, 2, colMeans(x)),
                  bounded = pmin(pmax(x, -1), 1))
      scores <- products(y,early,adult)
      report[[length(report)+1L]] <- data.frame(
        source = source_name, panel = panel_name, n = nrow(x), scale = method,
        genome_interval(scores, genes$chrom[take]))
      if (panel_name != "genes50" || method == "bounded") next
      pairs <- combn(ncol(y),2)
      left <- pairs[1, ]
      right <- pairs[2, ]
      comparisons[[length(comparisons)+1L]] <- data.frame(
        source = source_name, scale = method, n = nrow(y),
        left = colnames(y)[left], right = colnames(y)[right],
        same_stage = groups$stage[left] == groups$stage[right],
        product = colMeans(y[,left] * y[,right]))
      for (j in seq_len(ncol(y))) {
        reduced <- products(y,setdiff(early,j),setdiff(adult,j))
        omissions[[length(omissions)+1L]] <- data.frame(
          source = source_name, scale = method, omitted = colnames(y)[j], n = nrow(y),
          as.list(colMeans(reduced)))
      }
    }
  }
}
estimates <- bind_rows(report)
print(filter(estimates, panel == "genes50", scale == "raw", metric %in% c("p12_cross","adult_cross","diff")))
write_tsv(estimates, "cross_products")
write_tsv(bind_rows(comparisons), "cross_strata")
write_tsv(bind_rows(omissions), "stratum_influence")
