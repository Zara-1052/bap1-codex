# 10_rna/section_10f_equal_samples.R
# Are more genes affected in adulthood when cohort sizes are equal?
# Unit    Gene-level test, repeated over 21 overlapping sets of adult animals
# Inputs  10a annotation and samples, complete 10c release, 10d gene estimates
# Outputs 10_rna/equal_samples/ with common_counts.tsv, equal_n.tsv and fit tables
# From research/R in cleave run   Rscript 10_rna/section_10f_equal_samples.R

suppressPackageStartupMessages({library(tximport); library(DESeq2)})
input <- "10_rna/tables"
retained <- "/data2/codex/work/retained/rna/public_salmon"
adult_quant <- Sys.getenv("RNA_ADULT_QUANT", retained)
out <- Sys.getenv("RNA_EQUAL_DIR", "10_rna/equal_samples")
if (adult_quant != retained && out == "10_rna/equal_samples") stop("Choose an independent output path")
estimates <- file.path(out,"fits")
dir.create(estimates, showWarnings = FALSE, recursive = TRUE)
minimum_mean <- 50
minimum_fold <- 1.5
alpha <- .05
options(readr.num_threads = 1)
write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("%s/%s   %d rows\n", out, name, nrow(x)))
}

# 10f.1  Reconstruct the full gene-by-sample input including length offsets
samples <- read.delim(file.path(input,"public_rnaseq_biology.tsv"))
samples$condition <- factor(samples$condition, c("ctrl","mut"))
samples$sex <- factor(samples$sex)
samples$age <- factor(samples$age_days)
samples$stratum <- with(samples, interaction(age, sex, birth_date, collection_date, drop = TRUE))
samples$pair <- as.integer(sub(".*([1-7])$", "\\1", samples$public_name))
rownames(samples) <- samples$accession
early <- subset(samples, stage == "p12")
adult <- subset(samples, stage == "adult")
stopifnot(all(table(adult$pair, adult$condition) == 1L),
          all(tapply(adult$stratum, adult$pair, function(x) length(unique(x))) == 1L))
files <- setNames(file.path(ifelse(samples$stage == "adult", adult_quant, retained),
                            samples$accession, "quant.sf"), samples$accession)
transcripts <- read.delim(file.path(input,"gencode_vM10_transcript_gene.tsv"))
gene_data <- tximport(files, type = "salmon", tx2gene = transcripts[c("transcript_id","gene_id")],
                      countsFromAbundance = "no")
annotation <- read.delim(file.path(input,"gencode_vM10_genes_bed_coordinates.tsv"))
genes <- annotation[match(rownames(gene_data$counts), annotation$gene_id), ]
stopifnot(identical(genes$gene_id, rownames(gene_data$counts)),
          identical(colnames(gene_data$counts), samples$accession))

# 10f.2  Hold the family of eligible genes fixed for one sensitivity
# Mean fragments include both genotypes. This family is defined once on
# all animals before taking subsets. Compare to standard age-specific filtering.
genes$early_mean <- rowMeans(gene_data$counts[, early$accession])
genes$adult_mean <- rowMeans(gene_data$counts[, adult$accession])
common_genes <- subset(genes, chrom %in% paste0("chr", 1:19) &
                          early_mean >= minimum_mean & adult_mean >= minimum_mean)
write_tsv(common_genes["gene_id"], "common_counts.tsv")
cat("Eligible at both ages", nrow(common_genes), "of", nrow(genes), "\n")

# 10f.3  Compare three meanings of a call
# A significant test against zero followed by a magnitude screen need not
# pass a test against the 1.5-fold bound. Count both explicitly. For the fixed
# family, include missing p values as one in each new BH correction.
count_calls <- function(fit_table, scope) {
  tested <- fit_table
  if (scope == "common") {
    tested <- tested[match(common_genes$gene_id, fit_table$gene_id), ]
    tested$p[is.na(tested$p)] <- 1
    tested$bounded_p[is.na(tested$bounded_p)] <- 1
    tested$q <- p.adjust(tested$p, method = "BH")
    tested$bounded_q <- p.adjust(tested$bounded_p, method = "BH")
  }
  rules <- list(q_only = tested$q < alpha,
                q_and_1.5_fold = tested$q < alpha & abs(tested$logFC) > log2(minimum_fold),
                test_1.5_fold = tested$bounded_q < alpha)
  do.call(rbind, lapply(names(rules), function(criterion) {
    selected <- which(rules[[criterion]])
    delta <- tested$logFC[selected]
    stopifnot(all(is.finite(delta)))
    data.frame(scope, criterion, denominator = nrow(tested), valid_q = sum(!is.na(tested$q)),
               n = length(selected), up = sum(delta > 0), down = sum(delta < 0))
  }))
}

# 10f.4  Refit each cohort under both designs
# Retain paired adult suffixes with matching labels and dates. They index
# comparable strata, with no assumption about sibling or litter membership.
refit_cohort <- function(cohort, id) {
  cohort <- droplevels(cohort)
  stopifnot(all(table(cohort$condition) == if (id == "adult") 7 else 5))
  selected_data <- gene_data
  for (field in c("counts","abundance","length")) {
    selected_data[[field]] <- gene_data[[field]][, cohort$accession, drop = FALSE]
  }
  designs <- list(adjusted = if (id == "early") ~age + sex + condition else ~stratum + condition,
                  unadjusted = ~condition)
  rows <- list()
  for (model in names(designs)) {
    formula <- designs[[model]]
    design <- model.matrix(formula, cohort)
    stopifnot(qr(design)$rank == ncol(design))
    raw <- DESeqDataSetFromTximport(selected_data, cohort, formula)
    eligible <- rowSums(counts(raw)) >= 10L
    fit <- DESeq(raw[eligible, ], quiet = TRUE)
    comparison <- c("condition","mut","ctrl")
    zero <- as.data.frame(results(fit, contrast = comparison))
    bounded <- as.data.frame(results(fit, contrast = comparison,
                                      lfcThreshold = log2(minimum_fold), altHypothesis = "greaterAbs"))
    stopifnot(identical(rownames(zero), rownames(bounded)))
    tests <- data.frame(gene_id = rownames(zero), logFC = zero$log2FoldChange, SE = zero$lfcSE,
                        p = zero$pvalue, q = zero$padj, bounded_p = bounded$pvalue,
                        bounded_q = bounded$padj)
    readr::write_tsv(tests, file.path(estimates,paste0(id,"_",model,".tsv.gz")), num_threads = 1)
    if (id %in% c("early","adult")) {
      write_tsv(data.frame(gene_id = rownames(zero), zero), paste0(id,"_",model,"_full.tsv"))
    }
    counts_by_family <- rbind(count_calls(tests, "standard"), count_calls(tests, "common"))
    rows[[model]] <- data.frame(id, model, counts_by_family[c("scope","criterion")],
         per_group = nrow(cohort) / 2, df = nrow(design) - ncol(design),
         counts_by_family[c("denominator","valid_q","n","up","down")])
  }
  cat(id, "finished", format(Sys.time(), tz = "UTC"), "\n")
  do.call(rbind, rows)
}
early_results <- refit_cohort(early, "early")
adult_results <- refit_cohort(adult, "adult")
print(rbind(early_results, adult_results))

# 10f.5  Every five-of-seven choice contributes two fits
# The 21 subsets overlap, so their spread describes sensitivity to membership.
# It is not a set of independent replicates.
subsets <- combn(1:7, 5, simplify = FALSE)
subset_results <- lapply(subsets, function(ids) {
  group <- subset(adult, pair %in% ids)
  refit_cohort(group, paste0("adult_", paste0(ids, collapse = "")))
})
all_calls <- rbind(early_results, adult_results, do.call(rbind, subset_results))
stopifnot(nrow(all_calls) == 23L * 2L * 2L * 3L,
          !anyDuplicated(all_calls[c("id","model","scope","criterion")]))
write_tsv(all_calls, "equal_n.tsv")
sessionInfo()
