# 19_long_genes/assays.R
# Express each laboratory measurement as genes by biological libraries.
# See section_19e_common_genes.R for the population and 19f for one score.
source("19_long_genes/regions.R")

# A contact numerator of zero cannot support a finite log ratio.
positive_log <- function(x) {
  x[x <= 0] <- NA_real_
  log2(x)
}
# A log preference uses the conditional expectation. Supply is the
# difference between conditional and uniform log expectations. Their sum
# equals the unadjusted preference against the uniform expectation.
contact_values <- function(rows,log_signal = positive_log) {
  result <- list()
  for (scale in c("balanced","raw")) {
    prefix <- if (scale == "balanced") "" else "raw_"
    value <- function(field) rows[[paste0(scale,"_",field)]]
    for (target in c("enh","gene")) {
      observed <- log_signal(value(paste0("observed_",target)))
      uniform <- log_signal(value(paste0("expected_",target)))
      conditional <- log_signal(value(paste0("conditional_",target)))
      name <- paste0(prefix,target)
      result[[name]] <- observed-conditional
      result[[paste0(name,"_supply")]] <- conditional-uniform
      result[[paste0(name,"_uniform")]] <- observed-uniform
    }
    result[[paste0(prefix,"enh_gene")]] <- result[[paste0(prefix,"enh")]]-result[[paste0(prefix,"gene")]]
    mid <- value("cis_mid")
    distant <- value("cis_long")
    result[[paste0(prefix,"distant")]] <- log_signal(distant)-log_signal(mid)
    result[[paste0(prefix,"trans_cis")]] <- log_signal(value("observed_all"))-
      log_signal(mid+value("cis_far")+distant)
  }
  as.data.frame(result,check.names = FALSE)
}

# One row per gene. Sample order is fixed explicitly before reshaping.
contact_matrix <- function(counts,gids,part = "body",log_signal = positive_log) {
  d <- counts[counts$part == part, ]
  stopifnot(!anyDuplicated(d[c("gid","sample")]),nrow(d) == length(gids)*length(lab_maps))
  expected <- paste(rep(gids,length(lab_maps)),rep(lab_maps,each = length(gids)))
  i <- match(expected,paste(d$gid,d$sample))
  stopifnot(!anyNA(i))
  d <- d[i, ]
  reshape <- function(x) matrix(x,nrow = length(gids),dimnames = list(gids,lab_maps))
  width <- reshape(d$frac)
  stopifnot(all(width == width[,1]))
  list(fraction = width[,1],signals = lapply(contact_values(d,log_signal),reshape))
}

# A full set of indicator columns includes an intercept implicitly.
category_matrix <- function(x) {
  levels <- if (is.numeric(x)) sort(unique(x)) else sort(unique(as.character(x)),method = "radix")
  design <- outer(x,levels,"==")*1
  colnames(design) <- as.character(levels)
  design
}
# These matrices had library columns in separate contiguous blocks. Add
# them in library order at double precision. Extended-precision rowMeans
# can print a different final digit at a decimal midpoint.
library_mean <- function(x) {
  if (!nrow(x)) return(numeric())
  Reduce("+",lapply(seq_len(ncol(x)),function(i) x[,i]))/ncol(x)
}
assay <- function(name,age,stage,units,labels,mutant,nuisance,values) {
  design <- cbind(mutant = as.numeric(mutant),nuisance)
  x <- as.matrix(values)
  colnames(x) <- labels
  rownames(design) <- labels
  df <- nrow(design)-ncol(design)
  stopifnot(!anyDuplicated(labels),setequal(as.integer(mutant),0:1),length(labels) == ncol(x),
            nrow(design) == length(labels),all(is.finite(design)),df > 0,qr(design)$rank == ncol(design))
  # The first row of beta converts a library vector into its adjusted
  # mutant-minus-control coefficient. A missing value invalidates this gene.
  beta <- solve(crossprod(design),t(design))
  list(name = name,age = age,stage = stage,units = units,labels = labels,mutant = as.logical(mutant),
       x = x,design = design,beta = beta,df = df,mean = library_mean(x),base = library_mean(x[,!mutant,drop = FALSE]),
       change = drop(x %*% beta[1, ]),valid = rowSums(!is.finite(x)) == 0L)
}

estimate_interval <- function(estimate,variance,df) {
  se <- sqrt(variance)
  half <- qt(.975,df)*se
  data.frame(estimate = unname(estimate),se = unname(se),df,lo = unname(estimate-half),hi = unname(estimate+half))
}
# Biological-library uncertainty conditional on the chosen genes and
# weights. With an intercept alone use a two-sample Welch interval.
# With other strata use the model's residual variance.
estimate_score <- function(a,score) {
  stopifnot(length(score) == length(a$labels),all(is.finite(score)))
  control <- score[!a$mutant]
  mutant <- score[a$mutant]
  coefficients <- drop(a$beta %*% score)
  if (ncol(a$design) == 2L) {
    va <- var(control)/length(control)
    vb <- var(mutant)/length(mutant)
    variance <- va+vb
    df <- variance^2/(va^2/(length(control)-1)+vb^2/(length(mutant)-1))
    stopifnot(abs(coefficients[1]-(mean(mutant)-mean(control))) < 1e-9)
  } else {
    variance <- sum((score-a$design %*% coefficients)^2)/a$df*sum(a$beta[1, ]^2)
    df <- a$df
  }
  stopifnot(is.finite(variance),variance > 0)
  data.frame(estimate_interval(coefficients[1],variance,df),ctrl = mean(control),mut = mean(mutant),
    n_ctrl = length(control),n_mut = length(mutant),smallest_pair = min(mutant)-max(control),
    largest_pair = max(mutant)-min(control),row.names = NULL)
}
difference_across_ages <- function(early,adult) {
  var_early <- early$se^2
  var_adult <- adult$se^2
  variance <- var_early+var_adult
  df <- variance^2/(var_early^2/early$df+var_adult^2/adult$df)
  estimate_interval(adult$estimate-early$estimate,variance,df)
}
