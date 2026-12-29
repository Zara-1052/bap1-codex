# 08_pool_models/section_08b_adult_amount_and_share.R
# Does adult 5hmCG change reflect total modification or the balance of forms?
# Unit: autosomal interval in eight adult pools, sex-adjusted with or without batch.
# Inputs: 07c historical adult records and the matching sample key.
# Outputs: 08_pool_models/historical/{genes,peaks}_{sex,sex_batch}_models.tsv.gz,
# tables/adult_model_inputs.rds and tables/share_exclusions.tsv.gz
# Working directory: research/R
# Rscript 08_pool_models/section_08b_adult_amount_and_share.R

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
})
source("08_pool_models/paired_models.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
tables <- "08_pool_models/tables"
out <- "08_pool_models/historical"
for (p in c(out, tables)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
counts <- "07_regional_counts/historical"
meta <- read.delim("07_regional_counts/tables/adult_samples.tsv")
ids <- meta$sample_id
min_typed <- 10L
min_fraction <- .20
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
design <- list(sex = pool_designs(meta, FALSE)$genotype,
               sex_batch = pool_designs(meta, TRUE)$genotype)
print(design$sex_batch)
print(modelMatrixMeth(design$sex_batch))

# 1. Within a region, pool reads before calculating a library's fraction.
# Reserve 'share' for the fraction of typed modified calls that are 5hmC.
# Total modification also includes those with unassigned modification type.
amounts <- function(unit) {
  d <- data.table::fread(file.path(counts, paste0("adult_", unit, "_records.tsv.gz")),
                         data.table = FALSE, check.names = FALSE, na.strings = "NA")
  stopifnot(all(d$unit == unit), !anyDuplicated(d$source_idx))
  by_pool <- function(mark) as.matrix(d[paste0(ids, "_", mark)])
  n <- by_pool("total_c")
  m <- by_pool("mc")
  h <- by_pool("hmc")
  s <- by_pool("modc")
  stopifnot(all(n > 0), all(n >= s), all(s >= m + h))
  typed <- m + h
  # Each library must have both a usable count and a sufficient typed
  # fraction. Show the exact rows and pools that determine eligibility.
  share_ok <- rowSums(typed < min_typed | typed / n < min_fraction) == 0L
  exclusions <- which(typed < min_typed | typed / n < min_fraction, arr.ind = TRUE)
  reason <- data.frame(unit, source_idx = d$source_idx[exclusions[,1]],
    sample_id = ids[exclusions[,2]], typed = typed[exclusions], total_c = n[exclusions],
    too_few = typed[exclusions] < min_typed, low_fraction = (typed / n)[exclusions] < min_fraction)
  list(data = d, n = n, typed = typed, share_ok = share_ok, excluded = reason,
       successes = list(mc = m, hmc = h, modc = s, typed = typed, share = h, untyped = s - typed))
}
genes <- amounts("genes")
peaks <- amounts("peaks")
example <- which(genes$data$name == "Bap1")[1]
print(data.frame(sample_id = ids, total = genes$successes$modc[example, ] / genes$n[example, ],
                 share = genes$successes$share[example, ] / genes$typed[example, ], row.names = NULL))
print(head(genes$excluded))
saveRDS(list(meta = meta, design = design, genes = genes$share_ok, peaks = peaks$share_ok),
        file.path(tables, "adult_model_inputs.rds"))
data.table::fwrite(rbind(genes$excluded, peaks$excluded), file.path(tables, "share_exclusions.tsv.gz"),
                  sep = "\t")

# 2. Estimate one percentage contrast. Genotype is the last coefficient.
# The model and the direct mean contrast should agree in this balanced design.
fraction <- genes$successes$modc / genes$n
modc_percent <- pool_limma(fraction, design$sex_batch, genes$data$new_sites)
print(modc_percent[example, ])
cat("Total modification tests without a residual variance", sum(is.na(modc_percent$beta)), "\n")

# 3. Give each comparison its own BH family. An ineligible share does
# not enter its family. An unestimable model within a family has p = 1.
# Untyped rates reflect assay uncertainty and are diagnostic only.
fit_adult <- function(unit, adjustment) {
  input <- if (unit == "genes") genes else peaks
  d <- input$data
  fit_rows <- list()
  for (mark in names(input$successes)) {
    share <- mark == "share"
    keep <- if (share) input$share_ok else rep(TRUE, nrow(d))
    denominator <- if (share) input$typed else input$n
    success <- input$successes[[mark]][keep, , drop = FALSE]
    depth <- denominator[keep, , drop = FALSE]
    fraction <- success / depth
    control <- rowMeans(fraction[, meta$condition == "control"])
    mutant <- rowMeans(fraction[, meta$condition == "mutant"])
    if (mark %in% c("mc", "hmc"))
      stopifnot(max(abs(mutant - control - d[[paste0("new_", mark, "_delta")]][keep])) < 1e-8)
    methods <- if (mark %in% c("typed","untyped")) c("percent", "asin") else c("percent", "asin", "edgeR")
    for (method in methods) {
      fit <- if (method == "edgeR") paired_edge(success, depth, design[[adjustment]]) else
        pool_limma(fraction, design[[adjustment]], d$new_sites[keep], angular = method == "asin")
      # Effect sizes stay in percentage points. The fitted coefficient is
      # in points, radians or log2 odds depending on the method.
      row <- data.frame(source_idx = d$source_idx[keep], mark, method,
                        control = 100 * control, mutant = 100 * mutant, delta = 100 * (mutant - control), fit)
      stopifnot(all(is.finite(row$p)), all(row$q >= 0 & row$q <= 1))
      cat(unit, adjustment, mark, method, nrow(row), "eligible,",
          sum(row$q < .05 & row$beta > 0), "higher,", sum(row$q < .05 & row$beta < 0), "lower\n")
      fit_rows[[paste(mark, method)]] <- row
    }
  }
  path <- file.path(out, paste0(unit, "_", adjustment, "_models.tsv.gz"))
  write_precise(do.call(rbind, fit_rows), path)
  path
}
spec <- expand.grid(unit = c("genes","peaks"), adjustment = names(design), stringsAsFactors = FALSE)
saved <- parallel::mclapply(seq_len(nrow(spec)), function(i)
  fit_adult(spec$unit[i], spec$adjustment[i]), mc.cores = workers, mc.preschedule = FALSE)
if (any(vapply(saved, inherits, TRUE, "try-error"))) stop("Failure in an adult model. Inspect saved.")
print(unlist(saved))
print(sessionInfo())
