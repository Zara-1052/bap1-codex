# 08_pool_models/section_08a_replication.R
# How does allowing variation among eight DNA pools affect the calls?
# Unit: interval and mark, observed in eight measured libraries per stage.
# Inputs: 06a rounded per-pool fractions, 07c historical integer counts and samples.
# Outputs: 08_pool_models/historical/{stage}_{unit}_{exact,rounded}_{models,summary}
# and tables/designs.rds. Restored endpoints are examined in chapter 09.
# Working directory: research/R
# Rscript 08_pool_models/section_08a_replication.R

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})
source("08_pool_models/paired_models.R")
source("shared/precision.R")
data.table::setDTthreads(1)
out <- "08_pool_models/historical"
tables <- "08_pool_models/tables"
for (p in c(out, tables)) dir.create(p, showWarnings = FALSE, recursive = TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
count_dir <- "07_regional_counts/historical"
sample_dir <- "07_regional_counts/tables"
release_dir <- "06_reported_regions/historical"
samples <- lapply(setNames(c("P12", "adult"), c("P12", "adult")), function(age)
  read.delim(file.path(sample_dir, paste0(age, "_samples.tsv"))))
designs <- list(P12 = pool_designs(samples$P12, FALSE, TRUE),
                adult = pool_designs(samples$adult, TRUE, TRUE))
print(designs$P12$genotype)
print(designs$P12[[2]])
print(designs$adult$genotype)
saveRDS(designs, file.path(tables, "designs.rds"))

# 1. Compare the same P12 genes with two different units of information.
# Each pool contributes one proportion to limma. For edgeR we interleave
# successes and remaining calls within each pool, as shown for one gene.
genes <- data.table::fread(file.path(count_dir, "P12_genes_counts.tsv.gz"), data.table = FALSE)
ids <- samples$P12$sample_id
m <- as.matrix(genes[paste0(ids, "_mc")])
depth <- as.matrix(genes[paste0(ids, "_total_c")])
fraction <- m / depth
print(data.frame(pool = ids, methylated = m[1, ], other = depth[1, ] - m[1, ], rate = fraction[1, ],
                 row.names = NULL))
x <- designs$P12$genotype
print(edgeR::modelMatrixMeth(x))
first_fit <- pool_limma(fraction, x, genes$num_contexts, screen_fraction = TRUE)
cat("P12 genes at q < 0.05 using unweighted percentages", sum(first_fit$q < .05), "\n")

# 2. Keep q-value families separate by assay, stage, annotation, method and
# design. A diagnostic assignment splits the same physical pools. It tests
# sensitivity to labels and cannot establish a second biological effect.
compare_pools <- function(age, unit, inputs) {
  label <- paste(age, unit, sep = "_")
  meta <- samples[[age]]
  ids <- meta$sample_id
  exact <- inputs == "exact"
  if (exact) {
    d <- data.table::fread(file.path(count_dir, paste0(label, "_counts.tsv.gz")), data.table = FALSE)
    coverage <- as.matrix(d[paste0(ids, "_total_c")])
    stopifnot(all(coverage > 0))
  } else {
    d <- data.table::fread(file.path(release_dir, paste0(label, ".tsv.gz")), data.table = FALSE)
    d$source_idx <- seq_len(nrow(d)) - 1L
    d <- d[d$autosome, ]
  }
  stopifnot(!anyDuplicated(d$source_idx))
  regions <- list(all = rep(TRUE, nrow(d)), lt50 = d$num_contexts < 50,
                  ge1000 = d$num_contexts >= 1000, filtered = d$analysis)
  if (unit == "peaks") for (group in unique(d$Annotation)) regions[[group]] <- d$Annotation == group
  results <- summaries <- list()
  for (mark in c("mc", "hmc")) {
    y <- as.matrix(d[paste0(ids, "_", mark)])
    rate <- if (exact) y / coverage else y
    stopifnot(all(is.finite(rate)), min(rate) >= 0, max(rate) <= 1)
    delta <- rowMeans(rate[, 5:8]) - rowMeans(rate[, 1:4])
    limit <- if (exact) 1e-8 else .00101
    stopifnot(max(abs(delta - d[[paste0(mark, "_delta")]])) < limit)
    reported_q <- d[[paste0(mark, "_q")]]
    for (key in names(designs[[age]])) {
      design <- designs[[age]][[key]]
      methods <- c("arcsine", "unweighted")
      selected <- names(designs[[age]])[c(1L, 2L, length(designs[[age]]))]
      if (exact && key %in% selected) methods <- c(methods, "edgeR")
      for (method in methods) {
        fit <- if (method == "edgeR") paired_edge(y, coverage, design) else
          pool_limma(rate, design, d$num_contexts, angular = method == "arcsine", screen_fraction = TRUE)
        called <- fit$q < .05
        stopifnot(all(is.finite(fit$p)), all(fit$p >= 0 & fit$p <= 1))
        if (key == "genotype") {
          results[[paste(mark, method)]] <- data.frame(source_idx = d$source_idx, mark, method,
              estimate = fit$beta, se = fit$se, df = fit$df, p = fit$p, q = fit$q, delta, released_q = reported_q)
        }
        cat(label, inputs, mark, key, method, sum(called), "calls\n")
        for (group in names(regions)) {
          i <- regions[[group]]
          summaries[[length(summaries) + 1L]] <- data.frame(stage = age, inputs, kind = unit, region = group,
            mark, design = key, method, n = sum(i), estimable = sum(is.finite(fit$beta[i])),
            p05 = sum(fit$p[i] < .05), q05 = sum(called[i]),
            pos = sum((fit$beta > 0 & called)[i]), neg = sum((fit$beta < 0 & called)[i]),
            released = sum(reported_q[i] < .05), also_released = sum((reported_q < .05 & called)[i]))
        }
      }
    }
  }
  prefix <- file.path(out, paste0(label, "_", inputs))
  write_precise(do.call(rbind, results), paste0(prefix, "_models.tsv.gz"))
  data.table::fwrite(do.call(rbind, summaries), paste0(prefix, "_summary.tsv"), sep = "\t")
  prefix
}
# 3. The original adult comparison had rounded fractions only. Its exact
# count counterpart with alternate adjustment sets is in 08b.
families <- expand.grid(unit = c("genes", "peaks"), stage = c("P12", "adult"),
                        inputs = c("exact", "rounded"), stringsAsFactors = FALSE)
families <- subset(families, !(stage == "adult" & inputs == "exact"))
written <- parallel::mclapply(seq_len(nrow(families)), function(i)
  compare_pools(families$stage[i], families$unit[i], families$inputs[i]),
  mc.cores = workers, mc.preschedule = FALSE)
if (any(vapply(written, inherits, TRUE, "try-error"))) stop("Pool model failed. Inspect written.")
cat("Saved", length(written), "model families under", out, "\n")
print(sessionInfo())
