# 08_pool_models/section_08c_wald.R
# How does a read-level Wald test respond to excess variation between pools?
# Unit: region with eight success and total counts. Sex and adult batch are
# represented by fixed effects. The genotype term is always the second column.
# Inputs: original boundaries recounted by 07c, design definitions from 08a.
# Outputs: 08_pool_models/historical/*wald*.tsv.gz and *dispersion.tsv,
# tables/wald_comparison.tsv and tables/wald_diagnostics.tsv
# Working directory: research/R
# Rscript 08_pool_models/section_08c_wald.R

source("08_pool_models/binomial.R")
source("shared/precision.R")
tables <- "08_pool_models/tables"
out <- "08_pool_models/historical"
records <- "07_regional_counts/historical"
designs <- readRDS(file.path(tables, "designs.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
data.table::setDTthreads(1L)
read_panel_counts <- function(age, unit) {
  file <- paste0(age, "_", unit, if (age == "P12") "_counts.tsv.gz" else "_records.tsv.gz")
  data.table::fread(file.path(records, file), na.strings = "NA", data.table = FALSE, check.names = FALSE)
}

# 1. The published method adds one success and one failure within each
# pool for the test only. Inspect the design and the P12 gene estimates
# before repeating the comparison without the addition.
x <- designs$P12$genotype[, c("(Intercept)", "gt", "male")]
ids <- rownames(x)
d <- read_panel_counts("P12", "genes")
m <- as.matrix(d[paste0(ids, "_mc")])
n <- as.matrix(d[paste0(ids, "_total_c")])
print(x)
example <- fit_binomial(m[1:25, ] + 1, n[1:25, ] + 2, x)
print(head(cbind(d[1:25, c("name","mc_delta")], example[c("beta","se","phi","wald","p_fixed")])))
# P values here are per interval. Recompute the adjusted values using
# the entire autosomal family below.

# 2. Stratify diagnostics by measured CpGs and minimum counts in both
# categories. Only the actual genotype contrast is compared to the release.
describe_dispersion <- function(fit, d, unit, mark, key, interior) {
  groups <- list(all = rep(TRUE, nrow(d)), both_states_10 = interior,
    lt50 = d$num_contexts < 50, `50to199` = d$num_contexts >= 50 & d$num_contexts <= 199,
    `200to999` = d$num_contexts >= 200 & d$num_contexts <= 999, ge1000 = d$num_contexts >= 1000)
  if (unit == "peaks") for (g in unique(d$Annotation)) groups[[g]] <- d$Annotation == g
  do.call(rbind, lapply(names(groups), function(group) {
    i <- which(groups[[group]])
    if (!length(i)) return(NULL)
    z <- fit[i, ]
    v <- z$phi[z$ok]
    row <- data.frame(layer = unit, mark, design = key, context = group, n = length(i),
       estimable = length(v), median_phi = median(v), phi90 = unname(quantile(v, .9)),
       phi95 = unname(quantile(v, .95)), phi_above_2 = sum(v > 2), median_depth = median(d$mean_coverage[i]))
    for (mode in c("fixed", "scaled", "scaled_t")) {
      positive <- z[[paste0("q_", mode)]] < .05
      row[[paste0("p05_", mode)]] <- sum(z[[paste0("p_", mode)]] < .05)
      row[[paste0("q05_", mode)]] <- sum(positive)
      row[[paste0("positive_", mode)]] <- sum(positive & z$beta > 0)
      row[[paste0("negative_", mode)]] <- sum(positive & z$beta < 0)
    }
    q <- d[[paste0(mark, "_q")]][i]
    delta <- d[[paste0(mark, "_delta")]][i]
    different <- z$ok & sign(z$beta) != sign(delta)
    row$released <- if (key == "genotype") sum(q < .05) else NA
    row$mean_delta <- if (key == "genotype") mean(delta) else NA
    row$disagree_direction <- if (key == "genotype") sum(different) else NA
    row$disagree_direction_called <- if (key == "genotype") sum(different & q < .05) else NA
    row
  }))
}

# 3. Compare the magnitude of the Wald z statistic with what was reported.
# Truncate both tails at the historical 1e-290 diagnostic bound only for
# this comparison. Use the actual, untruncated values for all BH tests.
diagnose <- function(fit, p, age, unit, mark, name) {
  selected <- fit$ok & p > 1e-290
  w <- abs(fit$wald[selected] - qchisq(p[selected], 1, lower.tail = FALSE))
  z <- abs(qnorm(pmax(p[fit$ok], 1e-290) / 2, lower.tail = FALSE) -
           qnorm(pmax(fit$p_fixed[fit$ok], 1e-290) / 2, lower.tail = FALSE))
  data.frame(age, unit, mark, name, compared = sum(selected), median_wald_gap = median(w),
             max_wald_gap = max(w), median_z_gap = median(z), max_z_gap = max(z),
             changed = sum((p.adjust(p, "BH") < .05) != (fit$q_fixed < .05)))
}

# 4. Historical P12 comparisons and balanced artificial assignments. Shift
# the diagnostic column to position 2 for the artificial test, retaining
# both biological covariates to absorb real genotype and sex differences.
p12_tests <- function(unit, addition) {
  d <- read_panel_counts("P12", unit)
  ids <- rownames(designs$P12$genotype)
  raw_depth <- as.matrix(d[paste0(ids, "_total_c")])
  summaries <- outputs <- diagnostics <- list()
  label <- paste0("P12_", unit, if (addition) "_published" else "")
  for (mark in c("mc", "hmc")) {
    raw <- as.matrix(d[paste0(ids, "_", mark)])
    interior <- rowSums(raw >= 10 & raw_depth - raw >= 10) == 8
    y <- raw + addition
    n <- raw_depth + 2 * addition
    p <- d[[paste0(mark, "_p")]]
    for (key in names(designs$P12)) {
      columns <- c("(Intercept)", if (key != "genotype") "diagnostic", "gt", "male")
      x <- designs$P12[[key]][, columns]
      test <- fit_binomial(y, n, x)
      cat(label, mark, key, sum(test$ok), "estimable,", sum(test$q_fixed < .05), "called\n")
      summaries[[paste(mark, key)]] <- describe_dispersion(test, d, unit, mark, key, interior)
      if (key == "genotype") {
        diagnostics[[mark]] <- diagnose(test, p, "P12", unit, mark, if (addition) "published" else "raw")
        outputs[[mark]] <- data.frame(test, mark, source_idx = d$source_idx, released_p = p,
          released_q = d[[paste0(mark, "_q")]], auto_q = p.adjust(p, "BH"),
          delta = d[[paste0(mark, "_delta")]], ncg = d$num_contexts)
      }
    }
  }
  write_precise(do.call(rbind, outputs), file.path(out, paste0(label, "_wald.tsv.gz")))
  write_precise(do.call(rbind, summaries), file.path(out, paste0(label, "_dispersion.tsv")))
  do.call(rbind, diagnostics)
}
runs <- expand.grid(unit = c("genes","peaks"), addition = c(1L, 0L), stringsAsFactors = FALSE)
early <- parallel::mclapply(seq_len(nrow(runs)), function(i)
  p12_tests(runs$unit[i], runs$addition[i]), mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(early, is.data.frame, TRUE))) stop("Inspect the failed P12 fit in early")
early_diagnostics <- do.call(rbind, early)
print(early_diagnostics)

# 5. The historical adult gene model included batch and the peak model
# did not. Holding the counts fixed, vary the adjustment in both families.
adult_design <- designs$adult$genotype[, c("(Intercept)", "gt", "male", "factor(batch)2")]
ids <- rownames(adult_design)
records_out <- comparison <- diagnostics <- list()
for (unit in c("genes", "peaks")) {
  d <- read_panel_counts("adult", unit)
  depth <- as.matrix(d[paste0(ids, "_total_c")])
  for (mark in c("mc", "hmc")) {
    y <- as.matrix(d[paste0(ids, "_", mark)])
    original_p <- d[[paste0(mark, "_p")]]
    reported <- d[[paste0(mark, "_delta")]]
    current <- d[[paste0("new_", mark, "_delta")]]
    old_q <- p.adjust(original_p, "BH")
    for (adjust in c("sex","sex_batch")) {
      design <- if (adjust == "sex") adult_design[, 1:3] else adult_design
      test <- fit_binomial(y + 1, depth + 2, design)
      stopifnot(all(test$ok))
      picked <- test$q_fixed < .05
      published <- old_q < .05
      sign_diff <- sign(test$beta) != sign(current)
      large <- d$new_sites >= 1000L
      key <- paste(unit, mark, adjust)
      quality <- diagnose(test, original_p, "adult", unit, mark, adjust)
      diagnostics[[key]] <- quality
      comparison[[key]] <- data.frame(unit, mark, design = adjust, n = nrow(d), called = sum(picked),
        old = sum(published), both = sum(picked & published), call_change = sum(picked != published),
        max_abs_z_error = quality$max_z_gap, median_abs_z_error = quality$median_z_gap,
        sign_diff = sum(sign_diff), sign_diff_called = sum(sign_diff & picked), median_phi = median(test$phi),
        n_large = sum(large), median_phi_large = median(test$phi[large]),
        q05_scaled = sum(test$q_scaled < .05), q05_scaled_t = sum(test$q_scaled_t < .05))
      records_out[[key]] <- data.frame(test, unit, mark, design = adjust, source_idx = d$source_idx,
                           historical_q_auto = old_q, new_diff = current, reported_diff = reported)
    }
  }
}
summary <- do.call(rbind, comparison)
print(summary)
write_precise(do.call(rbind, records_out), file.path(out, "wald_coefficients.tsv.gz"))
write_precise(summary, file.path(tables, "wald_comparison.tsv"))
write_precise(rbind(early_diagnostics, do.call(rbind, diagnostics)), file.path(tables, "wald_diagnostics.tsv"))
cat("Saved Wald fits in", out, "and diagnostics in", tables, "\n")
