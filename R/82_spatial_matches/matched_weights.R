# 82_spatial_matches/matched_weights.R
# Match by explicit comparison labels, retaining the stable row IDs
# shared by every band. The fitted and earlier windows use different
# rules for selecting a DNA pool.
source("82_spatial_matches/response_design.R")
model_keys <- c("mask","spec","model")
allocation_keys <- c(model_keys,"group","rot","fold")
measured_pairs <- c("F1","F2","M1","M2")
balance_file <- function(field,mask,spec,folder=match_fits)
  file.path(folder,paste(mask,spec,sep="_"),paste0(field,".rds"))
balance_results <- function(field,masks=supports,policies=specifications,folder=match_fits) {
  cells <- list()
  for (mask in masks) for (spec in policies)
    cells[[paste(mask,spec)]] <- readRDS(balance_file(field,mask,spec,folder))
  dplyr::bind_rows(cells)
}
# The earlier screens used a particular sex and a pair at each age.
# Keep their original relative weights after restricting to shared bands.
earlier_design <- function() {
  x <- assigned_weights()
  masks <- panel_masks()
  i <- match(x$row,masks$row)
  stopifnot(!anyNA(i))
  x <- x[masks$windows[i], ]
  x$mask <- "windows"
  x$spec <- x$comparison
  x$model <- "frozen"
  x$rot <- as.integer(substr(x$assignment,2,2))-1L
  x$fold <- as.integer(substr(x$assignment,3,3))-1L+2L*(substr(x$assignment,4,4)=="M")
  key <- do.call(paste,x[allocation_keys])
  x$w <- x$weight/ave(x$weight,key,FUN=sum)
  stopifnot(max(abs(rowsum(x$w,key)-1))<1e-9)
  x[c(allocation_keys,"row","w")]
}
