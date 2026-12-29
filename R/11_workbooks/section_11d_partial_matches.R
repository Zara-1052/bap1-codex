# 11_workbooks/section_11d_partial_matches.R
# Could read depth or sex explain the proposed library correspondence?
# Unit    One proposed one-to-one assignment of historical to public samples
# Inputs  10a metadata, 10c mapping, 10d fragments, 11a grids, 11c adult matches
#         and archived completion times for the partial analyses
# Output  11_workbooks/tables/ with sex checks, depth and fingerprint rankings
# From research/R in cleave run   Rscript 11_workbooks/section_11d_partial_matches.R

suppressPackageStartupMessages(library(dplyr))
out <- "11_workbooks/tables"
rna <- "10_rna/tables"
original_logs <- "../investigations/rna/logs"
y_markers <- c("Kdm5d","Eif2s3y","Uty","Ddx3y")
read_sheet <- function(name, dir = out) {
  read.delim(file.path(dir, paste0(name,".tsv")), quote = "", check.names = FALSE)
}
write_sheet <- function(x, name) {
  readr::write_tsv(x, file.path(out,paste0(name,".tsv")), num_threads = 1, na = "")
  cat(sprintf("%s   %d rows\n", name, nrow(x)))
}
short_name <- function(sample) sub("_P12$", "", sub("^young_", "", sample))
# Every ordered choice of k different historical IDs, including omissions.
assignments <- function(ids, k) {
  if (k == 1L) return(matrix(ids, ncol = 1L))
  do.call(rbind, lapply(seq_along(ids), function(i) cbind(ids[i], assignments(ids[-i], k - 1L))))
}

# 11d.1  Quantify a weak clue from visible count totals
# Different alignment and exclusion rates can change the fraction. Do not
# assume that a near match of depth proves identity.
metadata <- read_sheet("public_rnaseq_biology", rna)
runs <- read_sheet("public_rnaseq_samples", rna)
young <- metadata %>%
  filter(stage == "p12") %>%
  left_join(select(runs, accession, read_count), by = "accession", relationship = "one-to-one") %>%
  arrange(public_name)
releases <- c("p12_tads","p12_early_modality")
grids <- lapply(setNames(releases,releases), function(label) {
  d <- read_sheet(paste0(label,"_inferred_integer_counts"))
  rownames(d) <- d$gene_symbol
  d$gene_symbol <- NULL
  names(d) <- short_name(names(d))
  d
})
totals <- lapply(grids, colSums)
depth <- list()
for (release in releases) for (condition_name in c("ctrl","mut")) {
  candidates <- filter(young, condition == condition_name)
  values <- totals[[release]]
  old <- sort(grep(paste0("^",condition_name,"_"), names(values), value = TRUE))
  depth[[length(depth) + 1L]] <- data.frame(
    release, condition = condition_name, old_candidate = old, public_candidate = candidates$public_name,
    accession = candidates$accession, workbook_visible_count_total = values[old],
    public_read_pairs = candidates$read_count, inferred_gene_count_per_public_pair = values[old] / candidates$read_count)
}
depth <- bind_rows(depth)
write_sheet(depth, "p12_sorted_depth_correspondence_clue")
control_fraction <- median(filter(depth, release == "p12_tads", condition == "ctrl")$inferred_gene_count_per_public_pair)
visible <- c(totals$p12_tads, totals$p12_early_modality["mut_6"])
mutants <- filter(young, condition == "mut")
old_mutants <- grep("^mut_", names(visible), value = TRUE)
possible <- assignments(old_mutants, nrow(mutants))
stopifnot(nrow(possible) == 720L)
score_depth <- function(ids, public) {
  fraction <- visible[ids] / public$read_count
  data.frame(assignment_old_ids_in_public_order = paste(ids, collapse = ","),
             missing_old_id = paste(setdiff(old_mutants, ids), collapse = ","),
             rmse_to_control_median = sqrt(mean((fraction - control_fraction)^2)),
             min_fraction = min(fraction), max_fraction = max(fraction))
}
ranked <- bind_rows(lapply(seq_len(nrow(possible)), function(i) score_depth(possible[i, ], mutants))) %>%
  arrange(rmse_to_control_median)
print(head(ranked))
write_sheet(ranked, "p12_mutant_depth_assignment_heuristic")

# 11d.2  Estimate sex from the workbook and genomic-count assay
# These use the historical threshold of 50 normalized counts. The distinct
# Salmon ambiguity and stricter Xist combination are preserved in 11c.
adult_key <- read_sheet("adult_workbook_te_library_matches")
sex_rows <- list()
for (label in c("adult","adult_te",releases)) {
  sheet <- read_sheet(paste0(label,"_genes"), if (label == "adult_te") rna else out)
  columns <- if (label == "adult_te") grep("^normalized_",names(sheet),value = TRUE) else
    grep("ctrl|mut", names(sheet), value = TRUE)
  y <- as.matrix(sheet[match(y_markers,sheet$gene_symbol), columns])
  rownames(y) <- y_markers
  xist <- unlist(sheet[match("Xist",sheet$gene_symbol), columns], use.names = FALSE)
  med <- apply(y, 2, median)
  # Try the sorted candidate in each early release, retaining conflicting rows.
  if (label == "adult") {
    proposed <- adult_key$public_name[match(columns, adult_key$workbook_sample)]
  } else if (label == "adult_te") {
    proposed <- sub("^normalized_", "", columns)
  } else {
    proposed <- vapply(columns, function(name) {
      genotype <- if (grepl("mut",name)) "mut" else "ctrl"
      ordered <- sort(columns[grepl(genotype, columns)])
      young$public_name[young$condition == genotype][match(name,ordered)]
    }, character(1))
  }
  m <- metadata[match(proposed,metadata$public_name), ]
  inferred <- ifelse(med >= 50, "male","female")
  sex_rows[[label]] <- data.frame(source = label, workbook_sample = columns,
    median_Y_gene_normalized_count = med, rna_inferred_sex = inferred, t(y), Xist = xist,
    proposed_public_name = proposed, metadata_sex = m$sex, metadata_age_days = m$age_days,
    sex_matches_proposed_metadata = inferred == m$sex)
}
sex <- bind_rows(sex_rows)
print(with(sex, table(source, sex_matches_proposed_metadata)))
write_sheet(sex, "workbook_sex_rna_checks")
sex_map <- sex %>% filter(source %in% releases) %>%
  transmute(id = short_name(workbook_sample), rna_inferred_sex) %>% distinct()
stopifnot(!anyDuplicated(sex_map$id))
inferred <- setNames(sex_map$rna_inferred_sex, sex_map$id)

# 11d.3  Apply the sex constraint before judging depth similarity
sex_compatible <- function(ids, public) {
  candidates <- assignments(ids, nrow(public))
  keep <- apply(candidates, 1, function(x) all(inferred[x] == public$sex))
  candidates[keep, , drop = FALSE]
}
allowed <- list()
for (group in c("ctrl","mut")) {
  public <- filter(young, condition == group)
  ids <- grep(paste0("^",group,"_"),names(visible),value = TRUE)
  permitted <- sex_compatible(ids,public)
  for (i in seq_len(nrow(permitted))) {
    match_ids <- permitted[i, ]
    fractions <- visible[match_ids] / public$read_count
    allowed[[length(allowed) + 1L]] <- data.frame(
      group, old_ids_in_public_order = paste(match_ids, collapse = ","),
      missing_old_ids = paste(sort(setdiff(ids,match_ids)), collapse = ","),
      rmse_to_ctrl_depth_median = sqrt(mean((fractions - control_fraction)^2)),
      min_fraction = min(fractions), max_fraction = max(fractions))
  }
}
allowed <- bind_rows(allowed) %>% arrange(group, rmse_to_ctrl_depth_median)
print(allowed %>% group_by(group) %>% slice_head(n = 3))
write_sheet(allowed,"p12_sex_constrained_depth_assignments")

# 11d.4  Recover the exact sets visible at the time of partial analyses
# Concurrent quantifications finished out of order. Use their actual completion
# times and the list of reported snapshot sizes. Repeated log messages do not
# create new library observations.
log_files <- list.files(original_logs, "^quantify_public_rna.*[.]log$", full.names = TRUE)
events <- unlist(lapply(log_files, readLines), use.names = FALSE)
completed <- sort(grep(" SRR[0-9]+: complete$", events, value = TRUE))
order_of_completion <- unique(sub("^.* (SRR[0-9]+): complete$", "\\1", completed))
stopifnot(setequal(order_of_completion, metadata$accession))
qc <- read_sheet("public_salmon_qc", rna)
for (n in c(3:10,12,16,19,23)) {
  snapshot <- filter(qc, accession %in% head(order_of_completion,n))
  write_sheet(snapshot, paste0("public_salmon_qc_",n,"_libraries"))
}
early_order <- intersect(order_of_completion,young$accession)

# 11d.5  Independently compare expression fingerprints in those subsets
# Match the same six mutant and five control candidates in the common gene
# universe. Early snapshots used summed estimated fragments before DESeq2.
shared <- intersect(rownames(grids$p12_tads),rownames(grids$p12_early_modality))
old <- grids$p12_tads[shared, ]
alt <- grids$p12_early_modality[shared, ]
same <- intersect(names(old),names(alt))
stopifnot(all(old[same] == alt[same]))
old$mut_6 <- alt$mut_6
genes <- read_sheet("gencode_vM10_genes_bed_coordinates", rna)
genes <- filter(genes, !duplicated(gene_symbol), !duplicated(gene_symbol, fromLast = TRUE))
fragments <- read_sheet("salmon_all_estimated_gene_fragments", rna)
names_for_genes <- genes$gene_symbol[match(fragments$gene_id,genes$gene_id)]
common <- intersect(rownames(old), names_for_genes)
old <- old[common, ]
new <- fragments[match(common,names_for_genes), early_order]
rownames(new) <- common

# Use all old candidates in the initial abundance filter, then center the
# chosen subset anew for each possible assignment. Pairwise differences
# remove the common gene mean and directly compare within-genotype ordering.
fingerprints <- function(public, group) {
  ids <- grep(paste0("^",group), names(old), value = TRUE)
  x <- as.matrix(old[ids])
  y <- as.matrix(new[public$accession])
  include <- rowMeans(x) > 100 & rowMeans(y) > 100 &
             rowSums(x <= 0) == 0 & rowSums(y <= 0) == 0
  x <- log2(1 + x[include, , drop = FALSE])
  y <- log2(1 + y[include, , drop = FALSE])
  ry <- y - rowMeans(y)
  pairs <- combn(ncol(y), 2L)
  permitted <- sex_compatible(ids,public)
  bind_rows(lapply(seq_len(nrow(permitted)), function(i) {
    assignment <- permitted[i, ]
    trial <- x[,assignment,drop = FALSE]
    rx <- trial - rowMeans(trial)
    individual <- diag(cor(rx,ry))
    paired <- apply(pairs, 2, function(pair) {
      cor(rx[,pair[2]] - rx[,pair[1]], ry[,pair[2]] - ry[,pair[1]])
    })
    data.frame(group, n_genes = sum(include), n_completed = nrow(public),
               public_names = paste(public$public_name,collapse = ","),
               public_accessions = paste(public$accession,collapse = ","),
               historical_assignment = paste(assignment,collapse = ","),
               mean_residual_correlation = mean(individual),
               min_sample_residual_correlation = min(individual),
               mean_pair_contrast_correlation = mean(paired),
               individual_residual_correlations = paste(sprintf("%.5f",individual),collapse = ","))
  }))
}
for (n in c(3,5:10)) {
  available <- filter(young, accession %in% head(early_order,n))
  scores <- list()
  for (group in c("ctrl","mut")) {
    cohort <- filter(available, condition == group)
    if (nrow(cohort) < 2L) next
    scores[[group]] <- fingerprints(cohort, group)
  }
  ranked <- bind_rows(scores) %>% arrange(group, desc(mean_pair_contrast_correlation))
  write_sheet(ranked, paste0("p12_partial_fingerprint_",n,"_libraries"))
}
print(ranked %>% group_by(group) %>% slice_head(n = 2) %>%
        select(group, n_genes, historical_assignment, mean_pair_contrast_correlation))
