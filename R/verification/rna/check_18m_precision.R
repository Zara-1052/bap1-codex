# From research/R in mariner_env run   Rscript verification/rna/check_18m_precision.R
source("18_local_rna/tile_balance.R")
source("18_local_rna/tile_precision.R")
ref <- read_npz("verification/rna/reference_18/0158.npz")
features <- as.data.frame(ref$raw)
names(features) <- ref$names
z <- source_overlap_fit(features,ref$y)
native <- overlap_fit(features,ref$y)
print(c(nrow(ref$X),ncol(ref$X)))
print(c(standardization = max(abs(ref$X-z$standardized)),
        native_standardization = max(abs(ref$X-native$standardized)),
        coefficient = max(abs(ref$coefficient-z$coefficient)),
        native_coefficient = max(abs(ref$coefficient-native$coefficient)),
        weight = max(abs(ref$weight-z$weight)),
        native_weight = max(abs(ref$weight-native$weight))))
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
indices <- which(x$loss11 & x$distal & x$all_body > 2000 & (x$flag_both | x$flag_neither))
stopifnot(all(indices-1L == ref$idx))
actual <- tile_design(x[indices, ],values,indices,meta$size_factor,"11","add_control_RNA",3L)
fitted <- source_overlap_fit(actual,x$flag_both[indices])
print(cbind(raw = apply(abs(as.matrix(actual)-ref$raw),2,max),scaled = apply(abs(fitted$standardized-ref$X),2,max)))
print(max(abs(fitted$weight-ref$weight)))
stopifnot(max(abs(fitted$weight-ref$weight)) < 1e-9)
