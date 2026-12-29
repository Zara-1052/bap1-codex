# From research/R run   Rscript verification/rna/check_11fg.R
source("verification/rna/check_table.R")
sheets <- c("strata", "cross_products", "cross_strata", "stratum_influence",
            "call_summary","interactions")
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  key <- if (name == "call_summary") c("family","cut","model") else NULL
  compare_sheet(file.path("11_workbooks/tables",file), file.path("../reviews/final/rna",file),
                name, key = key)
}))
# The independent review also computed the product from a cross-product
# matrix for the common genes. Reuse no estimated product to form this check.
genes <- read.delim("10_rna/equal_samples/common_counts.tsv")$gene_id
md <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
deltas <- list()
for (name in c("p12","adult")) {
  label <- if (name == "p12") "p12_all_import" else "adult"
  path <- paste0("10_rna/tables/salmon_",label,"_adjusted_normalized_counts.tsv")
  m <- md[md$stage == name, ]
  tab <- read.delim(path, row.names = 1)
  y <- log2(as.matrix(tab[genes, m$accession]) + 1)
  strata <- split(m, interaction(m$sex,m$age_days,drop = TRUE))
  rows <- lapply(strata, function(s) {
    stopifnot(length(unique(s$birth_date)) == 1L, length(unique(s$collection_date)) == 1L)
    if (length(unique(s$condition)) < 2L) return(NULL)
    rowMeans(y[,s$accession[s$condition == "mut"], drop = FALSE]) -
      rowMeans(y[,s$accession[s$condition == "ctrl"], drop = FALSE])
  })
  deltas[[name]] <- do.call(cbind,rows)
}
mean_cross <- function(z) {
  products <- crossprod(z) / nrow(z)
  mean(products[upper.tri(products)])
}
observed <- c(p12_cross = mean_cross(deltas$p12), adult_cross = mean_cross(deltas$adult),
              shared = mean(crossprod(deltas$p12,deltas$adult)) / length(genes))
estimates <- subset(read.delim("11_workbooks/tables/cross_products.tsv"),
                    panel == "genes50" & scale == "raw" & source == "DESeq")
delta <- observed - estimates$mean[match(names(observed), estimates$metric)]
print(delta)
stopifnot(max(abs(delta)) < 1e-10)
write_checks(checks, "verification/rna/11fg.tsv")

# The figure contains 138 adjusted call points. Check their labels and
# the independent pairs behind the four plotted means after opening the PDF.
points <- read.delim("11_workbooks/tables/age_figure_counts.tsv")
raw <- subset(read.delim("../reviews/final/rna/equal_n.tsv"),model == "adjusted")
stopifnot(identical(points$id,raw$id),identical(points$n,raw$n),
          all(points$cohort == ifelse(raw$id == "early",1,ifelse(raw$id == "adult",3,2))))
pairs <- read.delim("11_workbooks/tables/age_figure_group_pairs.tsv")
means <- read.delim("11_workbooks/tables/age_figure_intervals.tsv")
for (i in seq_len(nrow(means))) {
  same <- pairs$source == means$source[i] & pairs$age == means$age[i]
  stopifnot(sum(same) == if (means$age[i] == "Adult") 10L else 3L,
            abs(mean(pairs$product[same])-means$mean[i]) < 1e-12)
}
cat("Figure contains",nrow(points),"adjusted call points and",nrow(pairs),"same-stage pairs\n")
