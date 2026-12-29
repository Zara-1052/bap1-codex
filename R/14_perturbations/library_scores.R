# 14_perturbations/library_scores.R
# Shared sources and donor-level RNA scores. See sections 14d onward.
source("14_perturbations/gene_comparisons.R")

# The label 'adult' denotes genomic TE counts. 'adult_salmon' remeasures the
# same animals by the transcriptome method. Early samples use Salmon.
rna_libraries <- function(stage, directory = "10_rna/tables") {
  age <- if (stage == "adult_salmon") "adult" else stage
  samples <- read.delim(file.path(directory,"public_rnaseq_biology.tsv"))
  m <- samples[samples$stage == age, ]
  if (stage == "adult") {
    x <- read.delim(file.path(directory,"adult_te_genes.tsv"))
    values <- as.matrix(x[grep("^normalized_",names(x))])
    colnames(values) <- sub("^normalized_","",colnames(values))
    rownames(values) <- x$gene_id_unversioned
    m$sample <- m$public_name
  } else {
    x <- read.delim(file.path(directory,paste0("salmon_",age,"_adjusted_normalized_counts.tsv")))
    values <- as.matrix(x[-1])
    rownames(values) <- sub("\\..*$","",x$gene_id)
    m$sample <- m$accession
  }
  if (age == "adult") {
    m$pair <- as.integer(sub(".*([1-7])$","\\1",m$public_name))
    strata <- unique(m[c("pair","age_days","sex","birth_date","collection_date")])
    stopifnot(nrow(strata) == 7L, all(table(m$pair,m$condition) == 1L))
  }
  stopifnot(setequal(colnames(values),m$sample),!anyDuplicated(rownames(values)))
  no_measurement <- rowSums(!is.na(values)) == 0L
  counts <- values[!no_measurement, , drop = FALSE]
  stopifnot(!anyNA(counts))
  list(counts = counts,metadata = m,excluded = rownames(values)[no_measurement])
}

# The outcome is a sample-level log RNA score. Estimate mutant minus control.
# Adult suffixes index matched comparisons. The younger model allows separate
# day and sex shifts. Use ordinary t intervals on these biological libraries.
library_effect <- function(score, metadata) {
  stopifnot(!anyDuplicated(names(score)),setequal(names(score),metadata$sample))
  m <- metadata
  m$value <- score[match(m$sample,names(score))]
  m$mutant <- as.integer(m$condition == "mut")
  if (all(m$stage == "adult")) {
    fit <- lm(value ~ factor(pair) + mutant,m)
  } else {
    fit <- lm(value ~ factor(sex) + factor(age_days) + mutant,m)
  }
  ci <- confint(fit,"mutant")
  data.frame(mut_minus_ctrl = unname(coef(fit)["mutant"]),ci_low = ci[1],ci_high = ci[2],
             pvalue = summary(fit)$coefficients["mutant",4],residual_df = fit$df.residual,
             control_mean = mean(m$value[m$mutant == 0]),mutant_mean = mean(m$value[m$mutant == 1]))
}

# Eligibility is independent of the published direction. Keep the gene order
# of the Bap1 effects and control counts matched by stable identifier.
eligible_rna <- function(effects, label, libraries, cutoff = 10) {
  ok <- effects$stage == label & effects$chrom %in% paste0("chr",1:19) &
    is.finite(effects$bap1) & !is.na(effects$baseline) & effects$baseline >= cutoff &
    effects$gid %in% rownames(libraries$counts)
  genes <- effects[ok, ]
  stopifnot(!anyDuplicated(genes$gid))
  list(genes = genes,log_counts = log2(libraries$counts[genes$gid, ,drop = FALSE] + 1))
}

# Compare two distinct panels on common support. Within a cell weight each
# arm uniformly, then weight the cell by its smaller arm. Return observed
# gene counts separately from total stratum weight.
balance_two_panels <- function(genes,log_counts,a,b,stratum = NULL) {
  left <- genes$gid %in% a
  right <- genes$gid %in% b
  stopifnot(!any(left & right),identical(genes$gid,rownames(log_counts)))
  if (!any(left) || !any(right)) return(NULL)
  if (is.null(stratum)) {
    score <- colMeans(log_counts[left, ,drop = FALSE]) - colMeans(log_counts[right, ,drop = FALSE])
    return(list(score = score,initial_a = sum(left),initial_b = sum(right),
                used_a = sum(left),used_b = sum(right),total = NA_real_))
  }
  cells <- split(seq_len(nrow(genes)),stratum,drop = TRUE)
  weight <- n_left <- n_right <- 0
  weighted_sum <- setNames(numeric(ncol(log_counts)),colnames(log_counts))
  for (cell in cells) {
    a_rows <- cell[left[cell]]
    b_rows <- cell[right[cell]]
    overlap <- min(length(a_rows),length(b_rows))
    if (overlap == 0) next
    contrast <- colMeans(log_counts[a_rows, ,drop = FALSE]) - colMeans(log_counts[b_rows, ,drop = FALSE])
    weighted_sum <- weighted_sum + overlap * contrast
    weight <- weight + overlap
    n_left <- n_left + length(a_rows)
    n_right <- n_right + length(b_rows)
  }
  if (!weight) return(NULL)
  list(score = weighted_sum / weight,initial_a = sum(left),initial_b = sum(right),
       used_a = n_left,used_b = n_right,total = weight)
}

# Append the adult transcriptome measurement to the TE and early effects.
# Adult control expression is based on its own adjusted Salmon count scale.
bap1_measurements <- function(rna = "10_rna/tables", out = "14_perturbations/tables") {
  effects <- read.delim(file.path(out,"bap1_effects.tsv.gz"),quote = "",na.strings = c("","NA"))
  adult <- read.delim(file.path(rna,"salmon_adult_adjusted_genes.tsv"))
  libraries <- rna_libraries("adult_salmon",rna)
  controls <- with(libraries$metadata,sample[condition == "ctrl"])
  baseline <- rowMeans(libraries$counts[,controls,drop = FALSE])
  adult$baseline <- baseline[match(adult$gene_id_unversioned,names(baseline))]
  salmon <- dplyr::transmute(adult, stage = "adult_salmon",gid = gene_id_unversioned,
     symbol = gene_symbol,chrom,start,end,length = end-start,
     block = paste0(chrom,":",floor((start + end) / 2 / 5000000)),
     baseline,bap1 = log2FoldChange,se = lfcSE,q = padj,biotype)
  result <- rbind(effects,salmon)
  stopifnot(!anyDuplicated(result[c("stage","gid")]))
  result
}

# Use the full eligible population for category boundaries unless the
# calling analysis explicitly passes a restricted comparison population.
adjustment_bins <- function(genes) {
  length <- quantile_band(log10(genes$length))
  abundance <- quantile_band(log2(genes$baseline + 1))
  cbind(category_columns(length,"length"),category_columns(abundance,"baseline"))
}
score_cells <- function(genes,matching) {
  if (matching == "unmatched") return(NULL)
  length <- as.integer(quantile_band(log10(genes$length)))
  if (matching == "length") return(length)
  stopifnot(matching == "length_baseline")
  expression <- as.integer(quantile_band(log2(genes$baseline)))
  interaction(length,expression,drop = TRUE,lex.order = TRUE)
}
