# 16_external_rna/section_16i2_historical_roundoff.R
# Historical diagnostic only. Why did control 1 compared with itself have a correlation?
# Unit    A gene measured twice using the same six GEO controls
# Inputs  16i corrected candidates, weights and eligible gene lists, 16c/d counts
# Outputs 16_external_rna/tables/control_panel_candidates_historical.tsv.gz
#         and control_panel_roundoff.tsv
# From research/R in mariner_env run   Rscript 16_external_rna/section_16i2_historical_roundoff.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
np <- reticulate::import("numpy",convert = FALSE)
out <- "16_external_rna/tables"
corrected <- read.delim(file.path(out,"control_panel_candidates.tsv.gz"))
design <- readRDS(file.path(out,"control_panel_weights.rds"))
genes <- read.delim(file.path(out,"control_panel_genes.tsv.gz"),quote = "")
controls <- rownames(design$weights)
first <- controls[1:6]
same <- which(design$labels$controls == paste(first,collapse = ";"))
stopifnot(length(same) == 1L,all(design$weights[first,same] == 1/6),
          all(design$weights[-(1:6),same] == 0))

# 16i2.1  Preserve the historical routes to a six-sample mean
# The denominator adds the six columns left to right, then divides by six.
# The numerator multiplies each value by the floating representation of
# one sixth and accumulates the products. Both means are identical in real
# arithmetic. Reuse the original BLAS product shape to expose the roundoff.
weighted_means <- function(counts,weights) {
  x <- np$asfortranarray(counts,dtype = "float64")
  w <- np$ascontiguousarray(weights,dtype = "float64")
  product <- np$matmul(x,w)
  as.numeric(reticulate::py_to_r(np$take(product,as.integer(same-1L),axis = 1L)))
}
historical <- corrected
diagnostics <- list()
for (feature in c("body","exon")) {
  table <- if (feature == "body") "body_counts_body.tsv.gz" else "star_counts_primary.tsv.gz"
  raw <- data.table::fread(file.path(out,table),data.table = FALSE,nThread = 1)
  counts <- as.matrix(raw[controls])
  rownames(counts) <- raw$gene_id
  cpm <- sweep(counts*1e6,2,colSums(counts),"/")
  measured <- filter(genes,measure == feature,eligible)
  clean <- filter(measured,!overlap_other_gene)
  groups <- list(all = measured,nonoverlap = clean,outside_selected = filter(measured,outside_selected),
                 nonoverlap_odd_chromosomes = filter(clean,chrom %in% paste0("chr",seq(1,19,2))),
                 nonoverlap_even_chromosomes = filter(clean,chrom %in% paste0("chr",seq(2,18,2))))
  for (group in names(groups)) for (method in c("mean_library_CPM","pooled_counts")) {
    genes_now <- groups[[group]]
    expression <- if (method == "mean_library_CPM") cpm else counts
    x <- expression[genes_now$gene_id,controls]
    reference <- Reduce("+",as.data.frame(x[,first]))/6
    candidate <- weighted_means(x,design$weights)
    ratio <- log2(candidate/reference)
    target <- genes_now$control_log_ratio
    index <- which(corrected$measure == feature & corrected$population == group &
                   corrected$normalization == method & corrected$controls == paste(first,collapse = ";"))
    stopifnot(length(index) == 1L,is.na(corrected$control_ratio_r[index]))
    historical$control_ratio_r[index] <- cor(target,ratio)
    historical$control_ratio_mad[index] <- median(abs((ratio-median(ratio))-(target-median(target))))
    diagnostics[[length(diagnostics)+1L]] <- data.frame(measure = feature,population = group,
      normalization = method,n = nrow(x),different_means = sum(candidate != reference),
      maximum_abs_log2_ratio = max(abs(ratio)),sd_log2_ratio = sd(ratio),
      historical = historical$control_ratio_r[index],corrected = NA_real_,
      change_in_median_discrepancy = corrected$control_ratio_mad[index]-historical$control_ratio_mad[index])
  }
}

# 16i2.2  Check the impact on every candidate ranking
# The reference's other score, Top1/Top2b versus control, remains defined.
# Its numerical input is the same six-sample mean to floating precision.
summaries <- bind_rows(diagnostics)
print(summaries)
ranks <- read.delim(file.path(out,"control_panel_ranks.tsv"))
historical_winners <- historical %>% filter(size == 6L) %>%
  group_by(measure,population,normalization) %>% slice_max(control_ratio_r,n = 10L,with_ties = FALSE) %>%
  mutate(rank = row_number()) %>% ungroup()
key <- c("measure","population","normalization","controls","rank")
unchanged <- inner_join(historical_winners,filter(ranks,size == 6L,objective == "control_ratio_r"),
                        by = key,relationship = "one-to-one")
stopifnot(nrow(unchanged) == 200L)
cat("All",nrow(unchanged),"affected top-ten ranking positions remain unchanged\n")
readr::write_tsv(summaries,file.path(out,"control_panel_roundoff.tsv"))
readr::write_tsv(historical,file.path(out,"control_panel_candidates_historical.tsv.gz"),num_threads = 1)
