# 43_specificity/atac_collections.R
# Reuse chapter 20's actual fragment counts. Each row of the denominator
# table describes all autosomal fragments of one biological library.
atac_libraries <- function(folder = "20_fragments/tables/site_counts") {
  libraries <- read.delim(file.path(folder,"libraries.tsv"))
  atac <- subset(libraries, assay == "ATAC")
  totals <- dplyr::bind_rows(lapply(atac$sample, function(id)
    read.delim(file.path(folder,paste0(id,".tsv")))))
  stopifnot(identical(atac$sample,totals$sample), length(unique(atac$collection)) == 2,
            all(table(atac$gt,atac$collection) == 3))
  atac$unique <- totals$unique
  atac
}

# Get one matrix per window and check every coordinate before filtering.
# Index 'i' is zero-based and refers to the full autosomal panel.
fragment_signal <- function(panel, sites, libraries, folder = "20_fragments/tables/site_counts") {
  layout <- readRDS(file.path(folder,"panels.rds"))$sites
  use <- which(layout$source == panel)
  stopifnot(length(use) == nrow(sites), all(layout$i[use] == seq_len(nrow(sites)) - 1L),
            all(layout$chrom[use] == sites$chrom), all(layout$center[use] == sites$center))
  counts <- lapply(libraries$sample, function(id) {
    readRDS(file.path(folder,paste0(id,".rds")))[use,c("unique_200","unique_500"),drop = FALSE]
  })
  per_ten_million <- function(column) {
    raw <- do.call(cbind,lapply(counts, function(x) x[,column]))
    colnames(raw) <- libraries$sample
    sweep(raw, 2L, libraries$unique, "/") * 1e7
  }
  list(core = per_ten_million("unique_200"), near = per_ten_million("unique_500"))
}

# The pseudocount protects a single-site estimate against zero. Genotype
# means at these sites come from three distinct animals per arm.
collection_change <- function(y, libraries, date) {
  used <- libraries$collection == date
  ctrl <- y[,used & libraries$gt == "ctrl",drop = FALSE]
  mut <- y[,used & libraries$gt == "mut",drop = FALSE]
  stopifnot(ncol(ctrl) == 3L, ncol(mut) == 3L)
  # Sum in sample order. Averaging in extended precision can split ties.
  control <- (ctrl[,1] + ctrl[,2] + ctrl[,3]) / 3
  mutant <- (mut[,1] + mut[,2] + mut[,3]) / 3
  data.frame(mean_signal = (mutant + control) / 2, change = log2((mutant + 1) / (control + 1)))
}

# One adult mutant and control in each sex-by-batch stratum. Match labels
# before computing the interval across these four differences.
adult_interval <- function(values, pools) {
  values <- as.matrix(values)
  adult <- pools$stage == "adult"
  ctrl <- which(adult & pools$condition == "control")
  mut <- which(adult & pools$condition == "mutant")
  key <- paste(pools$sex, pools$batch)
  stopifnot(length(ctrl) == 4L, length(mut) == 4L, !anyDuplicated(key[ctrl]), setequal(key[ctrl],key[mut]))
  mut <- mut[match(key[ctrl],key[mut])]
  differences <- values[mut, , drop = FALSE] - values[ctrl, , drop = FALSE]
  delta <- colMeans(differences)
  half <- qt(.975,3) * apply(differences,2,sd) / 2
  data.frame(delta, lo = delta - half, hi = delta + half, row.names = NULL)
}
