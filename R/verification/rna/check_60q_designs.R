# From research/R in mariner_env run   Rscript verification/rna/check_60q_designs.R
# Stream the original standardized matrices without saving a second copy.
source("60_composition/transfer_weights.R")
data <- "60_composition/tables"
tiles <- readRDS(file.path(data,"marker_tiles.rds"))
tiles$gc <- readRDS(file.path(data,"tile_activity.rds"))$gc
prior <- reticulate::import_from_path("replay_60q",path = "verification/rna",convert = FALSE)
draws <- readRDS(file.path(data,"transfer_chromosome_draws.rds"))
check <- array_from_file(prior$DRAW)
stopifnot(identical(dim(draws),dim(check)),all(draws == check))
cat(nrow(draws),"chromosome draws regenerated exactly\n")
results <- list()
kinds <- strsplit(Sys.getenv("ATLAS_CHEMISTRY","sum,mod"),",",fixed = TRUE)[[1]]
for (kind in kinds) {
  for (half in 0:1) {
    fits <- readRDS(file.path("60_composition/transfer",paste0(kind,"_",half,".rds")))
    profile <- granule_reference(tiles,half)
    invisible(prior$prepare(kind,half))
    for (fit in fits) {
      d <- fit$header
      x <- prior$model(d$panel,d$group)
      i <- fit$index
      stopifnot(length(i) == length(array_from_file(x[["index"]])),
                all(i-1L == array_from_file(x[["index"]])),all(fit$active == array_from_file(x[["active"]])))
      design <- activity_design(tiles[i, ],profile$profiles[i, ],profile$difference[i])
      settings <- fit$parameters
      p <- ncol(design)
      z <- sweep(sweep(design,2,settings$center[1:p],"-"),2,settings$scale[1:p],"/")
      gap <- abs(z-array_from_file(x[["design"]]))
      worst <- arrayInd(which.max(gap),dim(gap))
      results[[length(results)+1L]] <- data.frame(kind,d,n_design = length(z),
          max_design = max(gap),max_strength = max(abs(fit$strength-array_from_file(x[["degree"]]))),
          max_coef = max(abs(settings$coefficient-array_from_file(x[["beta"]]))),
          max_weight = max(abs(fit$weight-array_from_file(x[["weight"]]))),
          n_iter = nrow(fit$iterations),original_iter = reticulate::py_to_r(x[["iterations"]]),
          worst_tile = i[worst[1]]-1L,worst_term = colnames(z)[worst[2]])
      cat(kind,half,d$panel,d$group,length(z),"design entries\n")
    }
  }
}
summary <- do.call(rbind,results)
summary$pass <- with(summary,max_design <= 1e-9 & max_strength <= 1e-9 & max_weight <= 1e-9 &
                   max_coef <= 1e-9 & n_iter == original_iter)
print(apply(summary[c("max_design","max_strength","max_coef","max_weight")],2,max))
readr::write_tsv(summary,paste0("verification/rna/60q_designs_",paste(kinds,collapse = "_"),".tsv"),num_threads = 1)
stopifnot(all(summary$pass))
