# Rscript verification/dna/independent_glm.R
# Independent grouped-binomial GLM engines. The historical comparison
# used statsmodels and 256 sampled estimable rows in each model. Check
# its stored indices AND regenerate the draw using its actual RNG.
source("shared/formats.R")
source("verification/core/compare.R")
source("shared/precision.R")
Sys.setenv(JOBLIB_MULTIPROCESSING = "0")
data.table::setDTthreads(1L)
sm <- reticulate::import("statsmodels.api", convert = FALSE)
np <- reticulate::import("numpy", convert = FALSE)
folder <- "08_pool_models/historical"
designs <- readRDS("08_pool_models/tables/designs.rds")
early <- "../investigations/assay_model/results"
adult <- "../investigations/counts/results"
adult_old <- read_tsv(file.path(adult, "statsmodels_comparison.tsv.gz"))
adult_fit <- read_tsv(file.path(folder, "wald_coefficients.tsv.gz"))
records <- list()
for (stage in c("P12","adult")) for (unit in c("genes","peaks")) {
  name <- paste0(stage, "_", unit, if (stage == "P12") "_counts.tsv.gz" else "_records.tsv.gz")
  d <- read_tsv(file.path("07_regional_counts/historical", name))
  ids <- rownames(designs[[stage]]$genotype)
  n <- as.matrix(d[paste0(ids, "_total_c")])
  for (spec in if (stage == "P12") c("raw","published") else c("sex","sex_batch")) {
    x <- designs[[stage]]$genotype[, c("(Intercept)", "gt", "male", if (spec == "sex_batch") "factor(batch)2")]
    added <- as.integer(spec != "raw")
    if (stage == "P12") {
      prefix <- paste0("P12_", unit, if (added) "_published" else "")
      original <- read_tsv(file.path(early, paste0(prefix, "_statsmodels.tsv")))
      modeled <- read_tsv(file.path(folder, paste0(prefix, "_wald.tsv.gz")))
    } else {
      original <- adult_old[adult_old$unit == unit & adult_old$design == spec, ]
      modeled <- adult_fit[adult_fit$unit == unit & adult_fit$design == spec, ]
    }
    for (mark in c("mc", "hmc")) {
      z <- modeled[modeled$mark == mark, ]
      stored <- original[original$mark == mark, ]
      rng <- np$random$default_rng(431L)
      sample <- as.integer(reticulate::py_to_r(rng$choice(sum(z$ok), 256L, replace = FALSE))) + 1L
      ix <- which(z$ok)[sample]
      stopifnot(identical(z$source_idx, d$source_idx), identical(z$source_idx[ix], stored$source_idx))
      y <- as.matrix(d[paste0(ids, "_", mark)])
      # Use both IRLS implementations at the recorded rows. Recompute
      # the Pearson dispersion with residual degrees of freedom in R.
      checks <- lapply(ix, function(j) {
        cells <- cbind(y[j, ] + added, n[j, ] - y[j, ] + added)
        glm <- sm$GLM(np$ascontiguousarray(cells, dtype = "float64"),
                      np$ascontiguousarray(x, dtype = "float64"), family = sm$families$Binomial())
        m <- glm$fit(tol = 1e-10)
        stopifnot(reticulate::py_to_r(m$converged))
        oracle <- c(reticulate::py_to_r(m$params)[2], reticulate::py_to_r(m$bse)[2],
                    reticulate::py_to_r(m$pearson_chi2) / reticulate::py_to_r(m$df_resid))
        r <- glm.fit(x, cells, family = binomial(), control = glm.control(epsilon = 1e-12, maxit = 80L))
        se <- sqrt(diag(chol2inv(qr.R(r$qr))))[match(2L, r$qr$pivot)]
        dispersion <- sum((cells[,1] - rowSums(cells) * r$fitted.values)^2 /
                          (rowSums(cells) * r$fitted.values * (1 - r$fitted.values))) / r$df.residual
        rfit <- c(unname(r$coefficients[2]), unname(se), dispersion)
        own <- c(z$beta[j],z$se[j],z$phi[j])
        # Same coefficient, standard-error and dispersion criterion as
        # sample_audit in the source. No post-hoc tolerance adjustment.
        c(own - oracle, own - rfit, all(abs(own - oracle) <= 1e-7 + 5e-5 * abs(oracle)),
          all(abs(own - rfit) <= 1e-7 + 5e-5 * abs(rfit)))
      })
      xdiff <- as.data.frame(do.call(rbind, checks))
      names(xdiff) <- c("beta_diff","se_diff","disp_diff","beta_R","se_R","disp_R","match_sm","match_R")
      result <- data.frame(stage, unit, spec, mark, source_idx = stored$source_idx, xdiff)
      for (k in c("beta_diff","se_diff","disp_diff")) result[[paste0(k, "_vs_stored")]] <- result[[k]] - stored[[k]]
      records[[paste(stage, unit, spec, mark)]] <- result
      cat(stage, unit, spec, mark, "matches", sum(result$match_sm), sum(result$match_R), "\n")
    }
  }
}
all <- do.call(rbind, records)
write_precise(all, "verification/dna/independent_glm.tsv.gz")
print(vapply(all[6:ncol(all)], function(x) max(abs(x)), 0))
stopifnot(nrow(all) == 4096L, all(all$match_sm == 1), all(all$match_R == 1))
