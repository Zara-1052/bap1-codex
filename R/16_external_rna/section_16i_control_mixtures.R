# 16_external_rna/section_16i_control_mixtures.R
# Does genome-wide signal distinguish competing Top1/Top2b control subsets?
# Unit    One candidate mixture of 2, 4 or 6 of the 12 control libraries
# Inputs  16a manifest, 16c/d counts, 16f2 tracks and 14b verified gene sets
# Outputs 16_external_rna/tables/control_panel_{candidates,ranks,genes,weights}
# From research/R in cleave run   Rscript 16_external_rna/section_16i_control_mixtures.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/pooled_effects.R")
out <- "16_external_rna/tables"
tracks <- "16_external_rna/imported"
selected <- read.delim("14_perturbations/tables/published_gene_sets_verified.tsv")$gid
candidate_sizes <- c(2L,4L,6L)
batch <- 120L
autosomes <- paste0("chr",1:19)
manifest <- read.delim(file.path(out,"sample_manifest.tsv"),quote = "")
genes <- read.delim(file.path(out,"coverage_gene_annotation.tsv.gz"))
fans <- filter(manifest,assay == "FANS") %>% arrange(rep)
controls <- filter(fans,condition == "ctrl")
top <- filter(fans,condition == "top1_2b")$run_accession
ids <- controls$run_accession
first <- ids[controls$rep <= 6L]
stopifnot(identical(controls$rep,1:12),length(top) == 6L)

# 16i.1  Define every candidate before checking its similarity
# For library CPM average normalized signals. For pooled counts, the
# library-size ratio is a constant additive offset after taking logs.
# Both correlation and the median-centered discrepancy remove that offset.
sets <- unlist(lapply(candidate_sizes,function(n) combn(seq_along(ids),n,simplify = FALSE)),recursive = FALSE)
weights <- vapply(sets,function(index) as.numeric(seq_along(ids) %in% index)/length(index),numeric(length(ids)))
rownames(weights) <- ids
labels <- data.frame(size = lengths(sets),
  controls = vapply(sets,function(i) paste(ids[i],collapse = ";"),character(1)),
  reps = vapply(sets,function(i) paste(controls$rep[i],collapse = ";"),character(1)))
stopifnot(!anyDuplicated(labels$controls),all(abs(colSums(weights)-1) < 1e-12))
print(table(labels$size))
saveRDS(list(labels = labels,weights = weights),file.path(out,"control_panel_weights.rds"))

# 16i.2  Match unselected genes on all three tracks
# First measure control 2 relative to control 1. Then measure Top1/Top2b
# relative to control 2. A good mixture must predict both log ratios.
ctrl1 <- read_signal("ctrl_1",dir = tracks)
ctrl2 <- read_signal("ctrl_2",dir = tracks)
treated <- read_signal("top1_2b",dir = tracks)
comparison_genes <- function(measure) {
  feature <- if (measure == "body") "full_body" else "exon_union"
  file <- if (measure == "body") "body_counts_body.tsv.gz" else "star_counts_primary.tsv.gz"
  raw <- data.table::fread(file.path(out,file),data.table = FALSE,nThread = 1)
  count <- as.matrix(raw[c(ids,top)])
  rownames(count) <- raw$gene_id
  cpm <- sweep(count*1e6,2,colSums(count),"/")
  a <- genes[genes$gene_id %in% rownames(count), ]
  signal <- function(x) x[[feature]][match(a$gene_id,x$gene_id)]
  c1 <- signal(ctrl1)
  c2 <- signal(ctrl2)
  kd <- signal(treated)
  a$eligible <- a$biotype == "protein_coding" & a$chrom %in% autosomes &
    c1 >= 1 & c2 >= 1 & kd >= 1 &
    rowSums(cpm[a$gene_id,ids] > .1) == length(ids) & rowMeans(cpm[a$gene_id,top]) > .1
  a$control_log_ratio <- log_response(c2,c1,0)
  a$perturbed_log_ratio <- log_response(kd,c2,0)
  a$outside_selected <- !a$gene_id_unversioned %in% selected
  list(genes = a,mean_library_CPM = cpm,pooled_counts = count)
}

# Compare many candidate columns with one target. The discrepancy is
# median |(candidate - median candidate) - (target - median target)|.
similarity <- function(target,values) {
  y <- target-mean(target)
  centered <- sweep(values,2,colMeans(values),"-")
  correlation <- as.numeric(crossprod(y,centered))/(sqrt(sum(y^2))*sqrt(colSums(centered^2)))
  correlation[!is.finite(correlation)] <- NA_real_
  centered <- sweep(values,2,matrixStats::colMedians(values),"-")
  error <- matrixStats::colMedians(abs(centered-(target-median(target))))
  list(r = correlation,mad = error)
}
score_mixtures <- function(measured,data) {
  stopifnot(nrow(data) > 1000L)
  expressed <- measured[data$gene_id, ]
  reference <- rowMeans(expressed[,first])
  perturbation <- rowMeans(expressed[,top])
  # Split columns only for memory. Every column sees the same genes.
  subsets <- split(seq_len(ncol(weights)),ceiling(seq_len(ncol(weights))/batch))
  bind_rows(lapply(subsets,function(j) {
    candidate <- expressed[,ids] %*% weights[,j,drop = FALSE]
    # Correction. One candidate is the reference itself. Two arithmetic
    # routes to the same mean generated spurious variance in the archive.
    # Its log ratio is zero by construction and Pearson r is undefined.
    # 16i2 retains the historical result for that candidate alone.
    identical_reference <- labels$controls[j] == paste(first,collapse = ";")
    if (any(identical_reference)) candidate[,identical_reference] <- reference
    stopifnot(all(candidate > 0))
    control <- similarity(data$control_log_ratio,log2(candidate/reference))
    response <- similarity(data$perturbed_log_ratio,log2(perturbation/candidate))
    data.frame(labels[j, ],n_genes = nrow(data),control_ratio_r = control$r,control_ratio_mad = control$mad,
               perturbation_ratio_r = response$r,perturbation_ratio_mad = response$mad)
  }))
}

# 16i.3  Hold out chromosomes or all published selections
# Requiring a winner across these analyses protects against a decision
# driven only by the same selected genes used to match Table 3.
body <- comparison_genes("body")
exon <- comparison_genes("exon")
readr::write_tsv(bind_rows(body = body$genes,exon = exon$genes,.id = "measure"),
                 file.path(out,"control_panel_genes.tsv.gz"),num_threads = 1)
scores <- list()
for (measure in c("body","exon")) {
  data <- if (measure == "body") body else exon
  eligible <- filter(data$genes,eligible)
  nonoverlap <- filter(eligible,!overlap_other_gene)
  groups <- list(all = eligible,nonoverlap = nonoverlap,
    outside_selected = filter(eligible,outside_selected),
    nonoverlap_odd_chromosomes = filter(nonoverlap,chrom %in% autosomes[seq(1,19,2)]),
    nonoverlap_even_chromosomes = filter(nonoverlap,chrom %in% autosomes[seq(2,18,2)]))
  for (population in names(groups)) for (normalization in c("mean_library_CPM","pooled_counts")) {
    cat(measure,population,normalization,nrow(groups[[population]]),"genes\n")
    results <- score_mixtures(data[[normalization]],groups[[population]])
    scores[[length(scores)+1L]] <- data.frame(results,measure,population,normalization)
  }
}
candidates <- bind_rows(scores)
self <- candidates$controls == paste(first,collapse = ";")
stopifnot(all(is.na(candidates$control_ratio_r) == self))
cat(sum(self),"reference comparisons have no Pearson correlation\n")
readr::write_tsv(candidates,file.path(out,"control_panel_candidates.tsv.gz"),num_threads = 1,na = "")

# 16i.4  Keep ten candidates per objective and mixture size
# The two objectives have opposite directions. Compare all winning six-run
# subsets before using the assignment in the replicate-level models.
objectives <- c("control_ratio_r","perturbation_ratio_r","control_ratio_mad","perturbation_ratio_mad")
ranks <- bind_rows(lapply(objectives,function(field) {
  candidates %>% group_by(measure,population,normalization,size) %>%
    mutate(objective = field,rank = row_number(if (endsWith(field,"_r")) -.data[[field]] else .data[[field]])) %>%
    filter(rank <= 10L) %>% ungroup()
}))
print(count(filter(ranks,size == 6L,rank == 1L),reps))
readr::write_tsv(ranks,file.path(out,"control_panel_ranks.tsv"))
cat(nrow(candidates),"mixtures and",nrow(ranks),"ranked results saved under",out,"\n")
