# 10_rna/section_10g_influence.R
# Can omitting one animal reverse an RNA candidate's estimated direction?
# Unit    One genotype coefficient per gene on log2(normalized counts + 0.5)
# Inputs  10a sample metadata, 10d adjusted normalized counts and gene fits
# Outputs 10_rna/tables/influence.tsv and influence_by_sample.tsv
# From research/R run   Rscript 10_rna/section_10g_influence.R

out <- Sys.getenv("RNA_MODEL_DIR","10_rna/tables")
candidates <- c("Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Eomes","Gclm",
                "Slc2a3","Slc23a2","Cxxc4","Grin2c","Etv1","Brd4","Top1","Top2b")
samples <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")

# 10g.1  Fit each candidate on the transformed scale with matched covariates
# Exact age identifies the adult sex and collection strata in this data set.
# In early animals sex still needs a separate term. Keep the original count
# normalization fixed while deleting an animal from the least-squares fit.
estimate_change <- function(m, log_counts) {
  m <- droplevels(m)
  m$age <- factor(m$age_days)
  m$male <- as.integer(m$sex == "male")
  m$mutant <- as.integer(m$condition == "mut")
  design <- if (all(m$stage == "p12")) model.matrix(~0 + age + male + mutant, m) else {
    stopifnot(nrow(unique(m[c("age_days","sex","birth_date","collection_date")])) == nlevels(m$age))
    model.matrix(~0 + age + mutant, m)
  }
  y <- log_counts[m$accession, , drop = FALSE]
  fit <- lm.fit(design, y)
  stopifnot(fit$rank == ncol(design))
  df <- fit$df.residual
  v <- solve(crossprod(design))["mutant","mutant"]
  se <- sqrt(colSums(fit$residuals^2) / df * v)
  list(beta = fit$coefficients["mutant", ], half = qt(.975,df) * se)
}

# 10g.2  Contrast each full estimate with the omission range
# These are changes in average log counts. A DESeq2 coefficient uses the
# count likelihood and can differ even when the underlying libraries match.
summaries <- omissions <- list()
for (age in c("adult","p12")) {
  m <- samples[samples$stage == age, ]
  prefix <- file.path(out, paste0("salmon_",age,"_adjusted"))
  annotation <- read.delim(paste0(prefix,"_genes.tsv"))
  genes <- annotation[match(candidates,annotation$gene_symbol), ]
  counts <- read.delim(paste0(prefix,"_normalized_counts.tsv"),row.names = 1)
  stopifnot(all(genes$gene_id %in% rownames(counts)), identical(names(counts), m$accession))
  response <- t(log2(.5 + as.matrix(counts[genes$gene_id, ])))
  colnames(response) <- candidates
  full <- estimate_change(m,response)
  leave_one <- vapply(seq_len(nrow(m)), function(i) estimate_change(m[-i, ],response)$beta,
                      numeric(length(candidates)))
  colnames(leave_one) <- m$accession
  rownames(leave_one) <- candidates
  omissions[[age]] <- data.frame(stage = age, gene = rep(candidates,nrow(m)),
                                 omitted = rep(m$accession,each = length(candidates)),
                                 coefficient = as.vector(leave_one))
  summaries[[age]] <- data.frame(stage = age, gene = candidates, DESeq2_effect = genes$log2FoldChange,
    DESeq2_SE = genes$lfcSE, DESeq2_q = genes$padj, OLS_effect = full$beta,
    lo = full$beta - full$half, hi = full$beta + full$half,
    LOO_min = apply(leave_one,1,min), LOO_max = apply(leave_one,1,max))
}
influence <- do.call(rbind,summaries)
print(influence[,c("stage","gene","DESeq2_effect","OLS_effect","LOO_min","LOO_max")])
write.table(influence, file.path(out,"influence.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind,omissions), file.path(out,"influence_by_sample.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved estimates and all omitted-sample coefficients to", out, "\n")
