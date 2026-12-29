# 08_pool_models/section_08d_call_sets.R
# How much of the change in call count comes from adjustment, rounding
# or allowing measured pools to vary?
# Unit: an autosomal test, separately for genes and peaks.
# Inputs: 06a historical releases, 08a, 08c. Outputs: 08_pool_models/tables/
# {age}_{inputs}_{tested,both,enrichment}.tsv and chromosome_draws.rds.
# Working directory: research/R
# Rscript 08_pool_models/section_08d_call_sets.R

suppressPackageStartupMessages(library(dplyr))
source("08_pool_models/chromosome_risks.R")
source("shared/precision.R")
out <- "08_pool_models/tables"
models <- "08_pool_models/historical"
releases <- "06_reported_regions/historical"
draws <- draw_autosomes(paste0("chr", 1:19))
saveRDS(draws, file.path(out, "chromosome_draws.rds"))
read_rows <- function(path) data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = "NA")
cutoff <- .05

# 1. Recalculate BH on the autosomal family before changing the test.
# The original q included nonautosomes. Use the unadjusted mean sign
# only when the classifier lacks a fitted genotype coefficient.
matched_calls <- function(stage, unit, inputs) {
  prefix <- paste(stage, unit, sep = "_")
  d <- read_rows(file.path(releases, paste0(prefix, ".tsv.gz"))) %>%
    mutate(source_idx = row_number() - 1L) %>% filter(autosome)
  fit <- read_rows(file.path(models, paste0(prefix, "_", inputs, "_models.tsv.gz")))
  if (inputs == "exact") wald <- read_rows(file.path(models, paste0(prefix, "_published_wald.tsv.gz")))
  marks <- list()
  for (mark in c("mc", "hmc")) {
    y <- d[c("source_idx", "chrom","start","end","Annotation","name","analysis","num_contexts","mean_coverage")]
    y$delta <- 100 * d[[paste0(mark, "_delta")]]
    y$original <- d[[paste0(mark, "_q")]] < cutoff
    y$binomial <- p.adjust(d[[paste0(mark, "_p")]], "BH") < cutoff
    for (method in unique(fit$method)) {
      z <- fit[fit$method == method & fit$mark == mark, ]
      j <- match(d$source_idx, z$source_idx)
      stopifnot(!anyNA(j), !anyDuplicated(j), all(abs(z$released_q[j] - d[[paste0(mark, "_q")]]) < 1e-8))
      y[[method]] <- z$q[j] < cutoff
      y[[paste0(method,"_signed")]] <- sign(z$estimate[j])
    }
    if (inputs == "exact") {
      z <- wald[wald$mark == mark, ]
      j <- match(d$source_idx, z$source_idx)
      stopifnot(all(z$ok[j]), all(y$binomial == (z$q_fixed[j] < cutoff)))
      y$scaled <- z$q_scaled[j] < cutoff
      y$scaled_signed <- sign(z$beta[j])
    }
    y$all <- TRUE
    marks[[mark]] <- y
  }
  marks
}
example <- matched_calls("P12", "genes", "exact")
print(table(original = example$mc$original, autosomal_BH = example$mc$binomial))
print(table(autosomal_BH = example$mc$binomial, edgeR = example$mc$edgeR))

# 2. Compare each call set with the same reference and separate changes
# exceeding one or two percentage points from decisions at q < .05.
compare_methods <- function(stage, inputs) {
  tested <- both <- enrichment <- list()
  for (unit in c("genes", "peaks")) {
    data <- matched_calls(stage, unit, inputs)
    methods <- c("original","binomial","arcsine","unweighted", if (inputs == "exact") c("edgeR","scaled"), "all")
    for (method in methods) {
      for (mark in names(data)) {
        w <- data[[mark]]
        selected <- w[[method]]
        field <- paste0(method, "_signed")
        direction <- if (field %in% names(w)) w[[field]] else sign(w$delta)
        stopifnot(!anyNA(direction[selected]))
        groups <- list(autosomes = rep(TRUE, nrow(w)), clean = w$analysis, large = w$num_contexts >= 1000)
        for (subset in names(groups)) {
          i <- groups[[subset]]
          if (!any(i)) next
          keep <- selected & i
          changes <- abs(w$delta[keep])
          tested[[length(tested) + 1L]] <- data.frame(stage, inputs, unit, model = method, mark, subset,
            n = sum(i), called = sum(keep), higher = sum(keep & direction > 0), lower = sum(keep & direction < 0),
            discordant = sum(keep & direction * sign(w$delta) < 0), common_with_binomial = sum(keep & w$binomial),
            binomial_unique = sum(i & w$binomial & !selected), middle_abs_pp = median(changes),
            n_gt1 = sum(changes > 1), n_gt2 = sum(changes > 2))
        }
        if (unit == "peaks") for (status in c("K119ub_Up","K119ub_Down")) {
          sign <- if (status == "K119ub_Up") 1 else -1
          risk <- peak_risks(w, status, selected & direction == sign, draws)
          enrichment[[length(enrichment) + 1L]] <- data.frame(stage, inputs, unit, model = method,
                                                                mark, selection = status, risk)
        }
      }
      shared <- data$mc[[method]] & data$hmc[[method]]
      for (m in c(-1, 1)) for (h in c(-1, 1)) {
        joint <- shared & data$mc$delta * m > 0 & data$hmc$delta * h > 0
        both[[length(both) + 1L]] <- data.frame(stage, inputs, unit, method, n = length(shared),
                         both = sum(shared), sign_m = m, sign_h = h, actual_mean_signs = sum(joint))
      }
    }
  }
  list(tested = bind_rows(tested), both = bind_rows(both), enrichment = bind_rows(enrichment))
}
for (name in c("P12_exact","P12_rounded","adult_rounded")) {
  results <- compare_methods(sub("_.*", "", name), sub(".*_", "", name))
  print(filter(results$tested, subset == "autosomes", unit == "genes") %>%
          select(stage, inputs, model, mark, called, common_with_binomial))
  for (field in names(results)) write_precise(results[[field]],
        file.path(out, paste0(name, "_", field, ".tsv")))
}
cat("Saved model comparisons and the chromosome resampling multiplicities in", out, "\n")
