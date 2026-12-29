# 15_cell_identity/section_15b_maturation.R
# Which genes change across normal granule states, independently of Bap1?
# Unit    Donor pseudobulk for an annotated age and granule cell state
# Inputs  15a Sepp counts and matched donor metadata
# Outputs 15_cell_identity/tables/sepp_normal_development.tsv.gz and normalization
# From research/R in mariner_env run   Rscript 15_cell_identity/section_15b_maturation.R

suppressPackageStartupMessages(library(edgeR))
out <- "15_cell_identity/tables"
minimum_cells <- 25
metadata <- read.delim(file.path(out,"sepp_pseudobulk_samples.tsv"),check.names = FALSE,quote = "")
counts <- as.matrix(read.delim(file.path(out,"sepp_pseudobulk_counts.tsv.gz"),row.names = 1,
                              check.names = FALSE))
stopifnot(identical(colnames(counts),metadata$sample),all(counts >= 0),all(counts == round(counts)),
          all(colSums(counts) == metadata$total_counts))

# 15b.1  Define each low-to-high contrast
# Within an age, the same individual can contribute to two cell states. Use
# donor indicators for those contrasts. Across ages, animals are distinct.
definitions <- data.frame(
  contrast = c("P14_vs_P7_all","P14_vs_P7_defined","P14_vs_P7_diff2",
               "adult_vs_P14_defined","adult_vs_P14_all","P14_defined_vs_diff2",
               "P7_diff2_vs_GCP","P4_diff2_vs_GCP","P4_diff2_vs_diff1"),
  from_age = c("P7","P7","P7","P14","P14","P14","P7","P4","P4"),
  from_state = c("all_GC","GC_defined","GC_diff_2","GC_defined","all_GC","GC_diff_2",
                 "GCP","GCP","GC_diff_1"),
  to_age = c("P14","P14","P14","adult (9 weeks)","adult (9 weeks)","P14","P7","P4","P4"),
  to_state = c("all_GC","GC_defined","GC_diff_2","GC_defined","all_GC","GC_defined",
               "GC_diff_2","GC_diff_2","GC_diff_2"))
definitions$paired <- definitions$from_age == definitions$to_age
print(definitions)
write.table(definitions,file.path(out,"sepp_contrasts.tsv"),sep = "\t",row.names = FALSE,quote = FALSE)

# 15b.2  Fit the genotype-independent state contrasts
# Filter genes using the design for this contrast, recompute library sizes,
# then estimate TMM factors and robust dispersions. Positive means higher in
# the second age or state. The last design column compares high versus low.
results <- factors <- eligibility <- list()
for (i in seq_len(nrow(definitions))) {
  test <- definitions[i, ]
  left <- with(metadata,which(stage == test$from_age & state == test$from_state & n_nuclei >= minimum_cells))
  right <- with(metadata,which(stage == test$to_age & state == test$to_state & n_nuclei >= minimum_cells))
  m <- metadata[c(left,right), ]
  m$group <- factor(rep(c("low","high"),c(length(left),length(right))),levels = c("low","high"))
  if (test$paired) {
    donors <- intersect(m$donor[m$group == "low"],m$donor[m$group == "high"])
    m <- m[m$donor %in% donors, ]
    stopifnot(all(table(m$donor,m$group) == 1L))
    design <- model.matrix(~factor(donor) + group,m)
  } else {
    stopifnot(!anyDuplicated(m$donor))
    design <- model.matrix(~group,m)
  }
  stopifnot(all(table(m$group) >= 2),nrow(design) > ncol(design),qr(design)$rank == ncol(design))
  print(test$contrast)
  print(m[c("sample","stage","state","donor","group","n_nuclei","assay")])
  y <- DGEList(counts = counts[,m$sample],group = m$group)
  keep <- filterByExpr(y,design = design)
  eligibility[[test$contrast]] <- data.frame(gid = rownames(counts),contrast = test$contrast,keep)
  y <- y[keep, ,keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y,design,robust = TRUE)
  fit <- glmQLFit(y,design,robust = TRUE)
  qlf <- glmQLFTest(fit,coef = ncol(design))
  effects <- topTags(qlf,n = Inf,sort.by = "none")$table

  # 15b.3  Inspect direct donor means alongside the fitted coefficient
  # Only one adult donor used v2 chemistry, so keep these contrasts descriptive.
  raw_cpm <- cpm(y)
  log_cpm <- cpm(y,log = TRUE,prior.count = 2)
  low <- m$group == "low"
  high <- m$group == "high"
  effects$low_cpm <- rowMeans(raw_cpm[,low,drop = FALSE])
  effects$high_cpm <- rowMeans(raw_cpm[,high,drop = FALSE])
  baseline <- rowMeans(log_cpm[,low,drop = FALSE])
  effects$mean_log_difference <- rowMeans(log_cpm[,high,drop = FALSE]) - baseline
  effects$v2_only_mean_log_difference <- effects$v3_only_mean_log_difference <- NA_real_
  if (test$contrast == "adult_vs_P14_defined") {
    effects$v2_only_mean_log_difference <- rowMeans(log_cpm[,high & m$assay == "10x 3' v2",drop = FALSE]) - baseline
    effects$v3_only_mean_log_difference <- rowMeans(log_cpm[,high & m$assay == "10x 3' v3",drop = FALSE]) - baseline
  }
  effects$contrast <- test$contrast
  effects$gid <- rownames(effects)
  effects$n_low <- sum(low)
  effects$n_high <- sum(high)
  results[[test$contrast]] <- effects
  m$contrast <- test$contrast
  m$library_size_after_filter <- y$samples$lib.size
  m$norm_factor <- y$samples$norm.factors
  factors[[test$contrast]] <- m
}
normal <- do.call(rbind,results)
print(table(normal$contrast))
out_stream <- gzfile(file.path(out,"sepp_normal_development.tsv.gz"),"wt")
write.table(normal,out_stream,sep = "\t",quote = FALSE,row.names = FALSE)
close(out_stream)
write.table(do.call(rbind,factors),file.path(out,"sepp_normalization.tsv"),
            sep = "\t",quote = FALSE,row.names = FALSE)
readr::write_tsv(do.call(rbind,eligibility),file.path(out,"sepp_model_membership.tsv.gz"),num_threads = 1)
cat("Saved donor estimates, eligibility and normalization factors to",out,"\n")
sessionInfo()
