# 06_reported_regions/historical/section_06f_peak_and_cluster_helpers.R
# Which coordinates did the shared peak reader return, and how was
# clustering handled when a crosswise matrix had only two classes?
# Unit: one peak, or one dimension of a saved crosswise permutation result.
# Inputs: six lab DiffBind tables and the stored adult matrix objects.
# Outputs: 06_reported_regions/historical/annotations/{diffbind_counts,
# cluster_methods}.tsv and cluster_trees.rds
# Working directory: research/R
# Rscript 06_reported_regions/historical/section_06f_peak_and_cluster_helpers.R

source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
mariner <- file.path(repos, "mariner_hi-c")
downstream <- file.path(mariner, "biomodal/downstream")
tables <- file.path(downstream, "plots/visualizations/tables")
out <- "06_reported_regions/historical/annotations"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cutoff <- .05
inputs <- c(file.path(mariner, "peaks/diffbind", paste0(c("ATAC_allATAC","K27ac","K27me3","K119ub"),
     "_diffbind_results_summit_appended_ap.txt")),
   file.path(downstream, "peaks/03_2026_H3K36me2 files/260221_H3K36me2_macs2_narrow_diffbind_withsummits_results copy.txt"),
   file.path(downstream, "peaks/03_2026_H3K36me3 files/260221_seacr_stringent_summits_diffbind_results.txt"))
names(inputs) <- c("atac","k27ac","k27me3","k119ub","k36me2","k36me3")

# 1. The historical shared reader preferred summit coordinates when
# present, even if a particular record had no summit. Its printed count
# of significant peaks used all rows, before testing for usable coordinates.
read_binding <- function(file) {
  x <- read.delim(file, check.names = FALSE, quote = "", fill = TRUE)
  source <- if ("Summit_Chr" %in% names(x)) c("Summit_Chr","Summit_Start","Summit_End") else
    if ("seqnames" %in% names(x)) c("seqnames","start","end") else c("Chr","Start","End")
  stopifnot(all(c(source,"Fold","FDR") %in% names(x)))
  x[c("Chr","Start","End")] <- x[source]
  if (!"p.value" %in% names(x) && "p-value" %in% names(x)) x$p.value <- x[["p-value"]]
  x
}
labels <- lapply(names(inputs), function(mark) {
  x <- read_binding(inputs[[mark]])
  data.frame(mark, n = nrow(x), up = sum(x$FDR < cutoff & x$Fold > 0, na.rm = TRUE),
      down = sum(x$FDR < cutoff & x$Fold < 0, na.rm = TRUE),
      no_position = sum(!complete.cases(x[c("Chr","Start","End")])))
})
print(do.call(rbind, labels))
write_precise(do.call(rbind, labels), file.path(out,"diffbind_counts.tsv"))

# 2. A single pair has one distance, so cophenetic correlation is
# undefined. Follow the archived fallback for two rows. A singleton
# cannot support even a hierarchical tree. Report it explicitly.
cluster_association <- function(x, standardize = TRUE,
             methods = c("complete","average","single","ward.D2","median","centroid","mcquitty")) {
  if (nrow(x) < 2L) return(list(tree = NULL, correlations = NA_real_))
  if (standardize) x <- scale(x)
  distance <- dist(x, method = "euclidean")
  if (nrow(x) == 2L)
    return(list(tree = hclust(distance, method = methods[1]), correlations = NA_real_))
  trees <- lapply(methods, function(m) hclust(distance, method = m))
  agreement <- vapply(trees, function(z) cor(distance, cophenetic(z)), 0)
  list(tree = trees[[which.max(agreement)]], correlations = setNames(agreement,methods))
}

# 3. Restore row and column identity before reclustering the six matrices.
# This tests the clustering helper. The permutation matrices themselves
# are historical inputs and are not interpreted as a valid enrichment null.
f <- file.path(tables, c("permutation_34_dmr_marks.rds","permutation_35_atac_loops.rds","permutation_36_domains.rds"))
stored <- c(list(cw_34 = readRDS(f[1])), readRDS(f[2]), readRDS(f[3]))
trees <- list()
rows <- list()
for (name in names(stored)) {
  object <- attr(stored[[name]], "matrix")
  m <- object$GMat[object$FitRow$labels, object$FitCol$labels, drop = FALSE]
  for (dimension in c("row","column")) {
    data <- if (dimension == "row") m else t(m)
    tree <- cluster_association(data, standardize = FALSE, methods = "average")
    trees[[paste(name,dimension)]] <- tree$tree
    rows[[paste(name,dimension)]] <- data.frame(matrix = name, dimension, n = nrow(data),
       method = tree$tree$method, cophenetic = tree$correlations[1], fallback = nrow(data) == 2L)
  }
}
summary <- do.call(rbind,rows)
print(summary)
write_precise(summary, file.path(out, "cluster_methods.tsv"))
saveRDS(trees, file.path(out,"cluster_trees.rds"))
cat("Saved peak counts and matrix trees in", out, "\n")
