# 60_composition/section_60n_marker_mixtures.R
# Can marker-derived proportions predict an independent set of DNA changes?
# Unit    A separate constrained composition fit per laboratory pool
# Inputs  60h,k2 paired targets, laboratory and held-out reference markers
# Outputs 60_composition/tables/mixture_{weights,predictions,marker_fit}_* and marker_transfer_*
# From research/R in mariner_env run   Rscript 60_composition/section_60n_marker_mixtures.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/mixture_inputs.R")
out <- "60_composition/tables"
solver <- reticulate::import("scipy.optimize",convert = FALSE)
offset_limit <- 5

# 60n.1  Fit nonnegative weights summing to one for each individual library
# Permit a common additive measurement offset of ±5 pp. Work on fractions
# for numerical conditioning. The final coordinate represents that offset.
fit_mix <- function(reference,observation,maximum = offset_limit) {
  k <- ncol(reference)
  b <- cbind(reference/100,offset = 1)
  y <- observation/100
  error <- function(x) drop(b %*% as.numeric(reticulate::py_to_r(x)))-y
  objective <- function(x) sum(error(x)^2)
  gradient <- function(x) as.numeric(2*crossprod(b,error(x)))
  constraint <- reticulate::dict(type = "eq",
     fun = function(x) sum(as.numeric(reticulate::py_to_r(x))[1:k])-1,
     jac = function(x) c(rep(1,k),0))
  bounds <- cbind(c(rep(0,k),-maximum/100),c(rep(1,k),maximum/100))
  start <- c(rep(1/k,k),0)
  solution <- solver$minimize(objective,start,jac = gradient,method = "SLSQP",bounds = bounds,
      constraints = constraint,options = reticulate::dict(ftol = 1e-13,maxiter = 500L))
  if (!reticulate::py_to_r(solution$success)) stop(reticulate::py_to_r(solution$message))
  x <- array_from_file(solution$x)
  weights <- setNames(x[1:k],colnames(reference))
  offset <- 100*x[k+1L]
  residual <- observation-drop(reference %*% weights)-offset
  stopifnot(abs(sum(weights)-1) < 1e-7,all(weights >= -1e-8),abs(offset) <= maximum+1e-7,
            abs(sum(residual^2)/10000-reticulate::py_to_r(solution$fun)) < 1e-12)
  list(weights = weights,offset = offset,rmse = sqrt(mean(residual^2)))
}
tables <- mixture_tables("sum")
s <- mixture_data(tables)
first <- fit_mix(s$markers,s$lab_marker$ctrl1)
print(first)
cat("Predicted control 1 modification at ATAC-loss centers",
    sum(s$targets["atac_loss_core", ]*first$weights)+first$offset,"percent\n")

# 60n.2  Predict levels at the held-out biological targets
# Preserve per-library predictions before computing paired differences.
# These are possible weights from a marker fit. No direct abundance
# measurement separates altered methylation within a class from its mass.
project <- function(s,spec) {
  estimates <- lapply(pool_labels,function(label) fit_mix(s$markers,s$lab_marker[[label]]))
  weights <- vapply(estimates,"[[",numeric(length(s$classes)),"weights")
  colnames(weights) <- pool_labels
  rownames(weights) <- s$classes
  offset <- vapply(estimates,"[[",numeric(1),"offset")
  rmse <- vapply(estimates,"[[",numeric(1),"rmse")
  fit <- data.frame(spec,library = pool_labels,offset_pp = offset,rmse_pp = rmse,t(weights),row.names = NULL)
  score <- function(x) sweep(x %*% weights,2,offset,"+")
  z <- s$lab_target
  y <- s$lab_marker
  predictions <- genotype_summary(z["panel"],score(s$targets)) %>%
    mutate(spec = spec,observed = z$delta,observed_lo = z$lo,observed_hi = z$hi,residual = observed-delta)
  markers <- genotype_summary(y["panel"],score(s$markers)) %>%
    mutate(spec = spec,original = y$delta,observed_lo = y$lo,observed_hi = y$hi,
           reference_target = y$target,observed_control = y$control,observed_mutant = y$mutant)
  list(weights = fit,predictions = predictions,marker_fit = markers)
}

# 60n.3  Transfer each fitted solution between the two marker universes
# The control and mutant fits use the same target order. Score both
# high- and low-Granule lists and retain their signed residuals.
for (kind in c("sum","mod")) {
  tables <- mixture_tables(kind)
  systems <- lapply(setNames(versions,versions),function(spec) mixture_data(tables,spec))
  fits <- lapply(versions,function(spec) project(systems[[spec]],spec))
  names(fits) <- versions
  print(fits$primary$predictions %>% filter(panel %in% atac_targets) %>% select(panel,observed,delta,residual))
  for (field in c("weights","predictions","marker_fit")) {
    rows <- bind_rows(lapply(fits,"[[",field))
    readr::write_tsv(rows,file.path(out,paste0("mixture_",field,"_",kind,".tsv")),num_threads = 1)
  }
  transfer <- list()
  choices <- c(all = "all_tiles",away = "primary")
  for (training in names(choices)) {
    fit <- fits[[choices[[training]]]]$weights
    for (test in names(choices)) {
      target <- systems[[choices[[test]]]]
      for (j in seq_along(pool_labels)) {
        w <- as.numeric(fit[j,target$classes])
        prediction <- drop(target$markers %*% w)+fit$offset_pp[j]
        observed <- target$lab_marker[[pool_labels[j]]]
        residual <- observed-prediction
        gc <- target$lab_marker$target == "Granule"
        transfer[[length(transfer)+1L]] <- data.frame(fitted = training,scored = test,library = pool_labels[j],
           rmse = sqrt(mean(residual^2)),granule = w[1],offset = fit$offset_pp[j],
           residual_GClow = mean(residual[gc & target$lab_marker$arm == "low"]),
           residual_GChigh = mean(residual[gc & target$lab_marker$arm == "high"]))
      }
    }
  }
  readr::write_tsv(bind_rows(transfer),file.path(out,paste0("marker_transfer_",kind,".tsv")),num_threads = 1)
  cat(kind,length(fits)*8,"separate fits and",length(transfer),"transfer checks saved to",out,"\n")
}
