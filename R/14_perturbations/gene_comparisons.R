# 14_perturbations/gene_comparisons.R
# Helpers for matching by gene properties and uncertainty by genomic block.
# Source from the numbered sections. Each function takes a single population.
# Worked example   Rscript 14_perturbations/section_14c_directions.R

# Compute equally spaced quantiles by linear interpolation (type 7). A value
# on an interior boundary belongs to the bin on its left. Keep tied values
# together. Drop duplicate boundaries just as pandas.qcut(..., duplicates="drop").
# Return one-based labels and retain the effective boundaries for inspection.
quantile_band <- function(x, n = 10L) {
  observed <- sort(x[is.finite(x)])
  if (!length(observed)) stop("No finite values for binning")
  probability <- (0:n) * (1 / n)
  probability[n + 1L] <- 1
  # pandas Series.quantile passes percentages to numpy.percentile.
  fraction <- (probability * 100) / 100
  index <- (length(observed) - 1L) * fraction
  lower <- observed[floor(index) + 1L]
  upper <- observed[ceiling(index) + 1L]
  weight <- index - floor(index)
  boundary <- ifelse(weight < 0.5, lower + weight * (upper - lower),
                     upper - (1 - weight) * (upper - lower))
  edges <- unique(boundary)
  label <- if (length(edges) > 1L) {
    cut(x, edges, labels = FALSE, include.lowest = TRUE, right = TRUE)
  } else rep(NA_integer_, length(x))
  attr(label, "breaks") <- edges
  label
}

# A K-bin covariate contributes K-1 indicators. Category one is the reference.
# No numeric trend is imposed on distances between bin numbers.
category_columns <- function(bin, label) {
  levels <- seq_len(length(attr(bin, "breaks")) - 1L)
  x <- outer(bin, levels[-1L], "==")
  x[is.na(x)] <- FALSE
  storage.mode(x) <- "double"
  if (ncol(x)) colnames(x) <- paste0(label, levels[-1L])
  x
}

# Fit a least-squares response for each gene. To allow residual correlation
# within 5 Mb blocks, sum the score contributions over genes in each block
# before forming the sandwich covariance. The cluster correction uses the
# full number of design columns. The reported intervals are normal Wald.
# Return all coefficients, full covariance, design rank and residuals.
block_lm <- function(y, design, block) {
  stopifnot(length(y) == nrow(design), length(block) == nrow(design),
            all(is.finite(design)), all(is.finite(y)), !anyNA(block))
  n <- nrow(design)
  k <- ncol(design)
  # This pseudoinverse uses the same 1e-15 relative singular-value cutoff as
  # statsmodels OLS. Keep and report the rank even for redundant columns.
  decomp <- svd(design)
  used <- decomp$d > max(decomp$d) * 1e-15
  inverse <- decomp$v[, used, drop = FALSE] %*%
    (t(decomp$u[, used, drop = FALSE]) / decomp$d[used])
  coefficients <- setNames(drop(inverse %*% y), colnames(design))
  residuals <- y - drop(design %*% coefficients)
  block_scores <- rowsum(design * residuals, block, reorder = FALSE)
  groups <- nrow(block_scores)
  stopifnot(groups > 1L, n > k)
  bread <- tcrossprod(inverse)
  correction <- groups / (groups - 1) * (n - 1) / (n - k)
  covariance <- correction * bread %*% crossprod(block_scores) %*% t(bread)
  dimnames(covariance) <- list(colnames(design), colnames(design))
  se <- sqrt(pmax(0, diag(covariance)))
  names(se) <- names(coefficients)
  summary <- data.frame(term = names(coefficients), estimate = coefficients, se,
                        low = coefficients - qnorm(.975) * se, high = coefficients + qnorm(.975) * se)
  list(terms = summary, coef = coefficients, covariance = covariance, blocks = groups,
       rank = sum(decomp$d > max(decomp$d) * length(decomp$d) * .Machine$double.eps),
       residuals = residuals, r2 = 1 - sum(residuals^2) / sum((y - mean(y))^2))
}

# Restrict one panel to selected genes plus *unlisted* genes, then derive
# separate length and expression categories within that very population.
# An optional M10 length cutoff changes BOTH groups before fitting.
compare_direction <- function(population, direction, long_genes = FALSE) {
  selected <- !is.na(population$direction) & population$direction == direction
  unlisted <- is.na(population$direction)
  include <- (selected | unlisted) & (!long_genes | population$length >= 100000)
  data <- population[include, ]
  data$selected <- selected[include]
  if (min(sum(data$selected), sum(!data$selected)) < 3L) return(NULL)
  multiplier <- if (direction == "loss") -1 else 1
  data$signed_effect <- multiplier * data$bap1
  length_bin <- quantile_band(log10(data$length))
  expression_bin <- quantile_band(log2(data$baseline + 1))
  design <- cbind(const = 1, selected = as.integer(data$selected),
                  category_columns(length_bin, "length"), category_columns(expression_bin, "expression"))
  data$length_bin <- length_bin
  data$expression_bin <- expression_bin
  model <- block_lm(data$signed_effect, design, data$block)
  list(genes = data, design = design, fit = model,
       length_breaks = attr(length_bin, "breaks"), expression_breaks = attr(expression_bin, "breaks"))
}

# Numerical effects only for correlations. Exclude unresolved directions.
effect_correlations <- function(x) {
  available <- filter(x, direction %in% c("loss","gain"), is.finite(published_effect), is.finite(bap1))
  groups <- list(all = available, loss = filter(available, published_effect < 0),
                 gain = filter(available, published_effect > 0))
  bind_rows(lapply(names(groups), function(group) {
    genes <- groups[[group]]
    if (nrow(genes) < 5L) return(NULL)
    data.frame(group, n = nrow(genes), pearson = cor(genes$published_effect, genes$bap1),
               spearman = cor(genes$published_effect, genes$bap1, method = "spearman"))
  }))
}

# Quantify direction calls in each group and attach the same adjusted
# selected-minus-unlisted estimate to both rows. The latter is conditional
# on the observed cohort. Individual-library comparisons follow in 14d.
direction_summary <- function(comparison) {
  term <- comparison$fit$terms["selected", ]
  groups <- list(selected = comparison$genes$selected, other_not_listed = !comparison$genes$selected)
  bind_rows(lapply(names(groups), function(population) {
    genes <- comparison$genes[groups[[population]], ]
    y <- genes$signed_effect
    significant <- !is.na(genes$q) & genes$q < .05
    data.frame(population, n = length(y), mean_signed = mean(y), median_signed = median(y),
               n_concordant = sum(y > 0), n_opposite = sum(y < 0),
               n_nearzero = sum(abs(y) < .1), n_concordant_large = sum(y >= .25),
               n_opposite_large = sum(y <= -.25), n_concordant_fdr05 = sum(y > 0 & significant),
               n_opposite_fdr05 = sum(y < 0 & significant), median_gene_length = median(genes$length),
               median_baseline = median(genes$baseline), conditional_difference = term$estimate,
               conditional_ci_low = term$low, conditional_ci_high = term$high,
               clusters = comparison$fit$blocks)
  }))
}
