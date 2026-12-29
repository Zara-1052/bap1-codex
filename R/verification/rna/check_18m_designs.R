# From research/R in mariner_env run   Rscript verification/rna/check_18m_designs.R
# Run after replay_18.py. Recreate each model's rows in R independently.
suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/tile_balance.R")
out <- "18_local_rna/tables"
v <- "verification/rna/reference_18"
models <- read.delim(file.path(v,"models.tsv"),colClasses = c(split = "character"))
x <- tile_panel(out)
masks <- tile_subsets(x)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
parameters <- function(file) read.delim(file.path(out,file),colClasses = c(split = "character"))
main <- parameters("tile_balance_fit.tsv.gz")
main$ref <- sub("^both_minus_","",main$contrast)
arithmetic <- transform(parameters("tile_raw_fit.tsv.gz"),ref = "neither",subset = "distal_outside_ring",design = "arithmetic_RNA")
acetylation <- transform(parameters("ac_fit.tsv.gz"),ref = "no_ac_loss",design = "add_control_RNA")
fits <- bind_rows(main,arithmetic,acetylation)
ids <- c("split","direction","subset","ref","design","pair")
key <- function(d) do.call(paste,c(d[ids],sep = "|"))
groups <- split(fits,key(fits))
stopifnot(!anyDuplicated(key(models)),all(key(models) %in% names(groups)))
results <- list()
for (i in seq_len(nrow(models))) {
  model <- models[i, ]
  archived <- read_npz(file.path(v,model$file))
  mask <- x[[paste0(model$direction,model$split)]] & masks[[model$subset]]
  if (model$ref == "no_ac_loss") {
    idx <- which(mask)
    y <- x$flag_ac_loss[idx]
  } else {
    idx <- which(mask & (x$flag_both | x[[paste0("flag_",model$ref)]]))
    y <- x$flag_both[idx]
  }
  stopifnot(length(idx) == length(archived$idx),all(idx-1L == archived$idx),all(y == archived$y))
  features <- tile_design(x[idx, ],values,idx,meta$size_factor,model$split,model$design,model$pair)
  saved <- groups[[key(model)]]
  p <- ncol(features)
  stopifnot(identical(names(features),archived$names),identical(saved$term,c(archived$names,"intercept")))
  # Use recorded centers and SD to check the actual fitted design.
  z <- sweep(sweep(as.matrix(features),2,saved$center[1:p],"-"),2,saved$scale[1:p],"/")
  stopifnot(identical(dim(z),dim(archived$X)))
  beta <- saved$coefficient
  score <- drop(z %*% beta[1:p])+beta[p+1L]
  weight <- ifelse(y,1-plogis(score),plogis(score))
  diff <- abs(z-archived$X)
  worst <- arrayInd(which.max(diff),dim(z))
  results[[i]] <- data.frame(model,n_input_cells = length(z),max_design = max(diff),
    max_coef = max(abs(beta-archived$coefficient)),max_weight = max(abs(weight-archived$weight)),
    worst_tile = idx[worst[1]]-1L,worst_term = names(features)[worst[2]])
  if (i %% 25 == 0) cat(i,"of",nrow(models),"models checked\n")
}
comparison <- bind_rows(results)
comparison$pass <- with(comparison,max_design <= 1e-12 & max_coef <= 1e-9 & max_weight <= 1e-9)
readr::write_tsv(comparison,"verification/rna/18m_designs.tsv",num_threads = 1)
print(summary(comparison[c("max_design","max_coef","max_weight")]))
cat(sum(comparison$n_input_cells),"design cells across",nrow(comparison),"models\n")
if (!all(comparison$pass)) {
  print(head(comparison[!comparison$pass, ]))
  stop("See 18m_designs.tsv")
}
