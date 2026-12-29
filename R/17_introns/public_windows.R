# 17_introns/public_windows.R
# External RNA windows using the 17a disjoint annotation and 16d counts.
# One zero-based decile may contain several measured intronic pieces.
source("17_introns/intronic_windows.R")
source("16_external_rna/external_scores.R")
external_windows <- function(field,folder = "16_external_rna/tables") {
  annotation <- read.delim(file.path(folder,"reference_intronic_decile_annotation.tsv.gz"))
  counts <- data.table::fread(file.path(folder,paste0("reference_intronic_deciles_",field,".tsv.gz")),
                             data.table = FALSE,nThread = 1)
  annotation <- annotation[match(counts$GeneID,annotation$GeneID), ]
  stopifnot(identical(counts$GeneID,annotation$GeneID))
  x <- as.matrix(counts[-1])
  rownames(x) <- counts$GeneID
  gids <- sort(unique(annotation$gid),method = "radix")
  # Return the first and last sums for each definition on the same row order.
  ends <- lapply(end_windows,function(sides) {
    lapply(sides,function(group) sum_tenths(annotation,x,gids,group))
  })
  list(windows = ends,total = sum_tenths(annotation,x,gids,0:9)$counts,gids = gids)
}
arm_comparison <- function(a,b) {
  values <- list(a,b)
  result <- welch_contrast(values,c(1,-1)/lengths(values))
  data.frame(result,n_control = length(b),n_perturbed = length(a))
}
sample_groups <- function(membership,panel) {
  rows <- membership[membership$contrast == panel, ]
  list(control = rows$run_accession[rows$condition == "control"],
       treated = rows$run_accession[rows$condition == "perturbed"])
}
position_score <- function(rows) {
  x <- rows$windows$main
  log2(x$last$counts+.5)-log2(x$first$counts+.5)
}
