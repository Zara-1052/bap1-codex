# 20_fragments/section_20e_age_contrasts.R
# Does loss of Bap1 shift relative acetylation toward different sites at P12
# and in adults? What happens when we change how we count fragments?
# Unit: one library's ratio of mean counts at two defined sets of sites.
# Inputs: 20d site panels, window counts and library labels.
# Outputs: tables/site_groups.tsv.gz, library ratios, model results and age interactions.
# Working directory: research/R
# Rscript 20_fragments/section_20e_age_contrasts.R

library(data.table)
setDTthreads(1L)
source("20_fragments/library_contrasts.R")
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
count_dir <- Sys.getenv("BAP1_SITE_DIRECTORY",file.path(out,"site_counts"))
panels <- readRDS(file.path(count_dir, "panels.rds"))
sites <- panels$sites
libraries <- fread(file.path(count_dir, "libraries.tsv"))
methods <- c("proper","q30","unique","short","nucleosomal","long")
assays <- c("H3K27acEarly", "H3K27acLate", "ATAC")
if (nzchar(Sys.getenv("BAP1_COUNT_ASSAY"))) assays <- Sys.getenv("BAP1_COUNT_ASSAY")

# 20e.1  Choose developmental loci without using the Bap1 genotypes ----
# In the Frank cerebellum reference, compare sites gaining an acetylation
# peak late with sites carrying one only early. Retain each excluded row
# with its flags in panels$frank so it is possible to trace individual sites.
frank <- panels$frank
frank_index <- which(sites$source == "frank")
eligible <- frank$clean & frank$distal
early_sites <- frank_index[eligible & frank$ac_class == "Early"]
late_sites <- frank_index[eligible & frank$ac_class == "Late"]
groups <- list(FrankEarly = early_sites, FrankLate = late_sites,
               FrankEarlyBoth = frank_index[eligible & frank$ac_class == "Early" & frank$dhs_class == "Both"],
               FrankLateBoth = frank_index[eligible & frank$ac_class == "Late" & frank$dhs_class == "Both"])
cat("Frank loci:", length(early_sites), "early and", length(late_sites), "late\n")

# Inspect one full calculation. The unit here is the preparation. A site
# with no fragment contributes zero, so the number of sites stays fixed.
example_sample <- libraries[assay == assays[1] & gt == "ctrl", sample][1]
example <- readRDS(file.path(count_dir, paste0(example_sample, ".rds")))
late <- mean(example[late_sites, "unique_500"])
early <- mean(example[early_sites, "unique_500"])
cat(example_sample, "late and early means", late, early, "log2 ratio", log2(late / early), "\n")
print(cbind(sites[head(late_sites)], counts = example[head(late_sites), "unique_500"]))

# 20e.2  Compare maturation steps and alternative sites ----
# Restrict each lineage contrast first to peaks with separate centers, then
# to peaks disjoint from Frank peaks. These are two alternatives. ATAC loss
# and gain are genotype-selected and therefore descriptive.
lineage_index <- which(sites$source == "lineage")
lineage <- panels$lineage
unclassified <- lineage[lineage$primary & is.na(lineage$ref_type), ]
cat(nrow(unclassified), "primary lineage sites have no assigned state and are excluded from state contrasts.\n")
states <- c("GCP_postnatal","GC_diff_P4P7","GC_mature_P4P7","GC_diff_P14","GC_mature_P14","GC_mature_P63")
for (state in states) {
  use <- lineage$primary & !is.na(lineage$ref_type) & lineage$ref_type == state
  groups[[state]] <- lineage_index[use]
  groups[[paste0(state,"_separate")]] <- lineage_index[use & lineage$separate_frank]
  groups[[paste0(state,"_disjoint")]] <- lineage_index[use & lineage$no_frank_peak]
}
atac <- panels$atac
atac_index <- which(sites$source == "atac")
for (tag in c("loss","gain","other"))
  groups[[tag]] <- atac_index[atac$selected & atac$direction == tag]
if (anyNA(unlist(groups))) stop("Check missing labels at selected sites")
site_groups <- rbindlist(lapply(names(groups), function(label) {
  id <- groups[[label]]
  cbind(sites[id], data.table(group = label, count_row = id))
}))
print(site_groups[, .N, by = group])
fwrite(site_groups, file.path(out, "site_groups.tsv.gz"), sep = "\t")

# Every later state is a possible numerator. The original set contains
# thirteen of the fifteen pairwise contrasts among the six atlas states.
# List the chosen comparisons explicitly to preserve the exploratory set.
maturation <- matrix(c(6,5, 5,4, 6,4, 6,1, 3,1, 2,1, 3,2,
                       5,3, 6,3, 4,2, 5,1, 4,1, 6,2), ncol = 2, byrow = TRUE)
definitions <- data.table(numerator = c("FrankLate","FrankLateBoth","loss","gain","loss"),
                          denominator = c("FrankEarly","FrankEarlyBoth","other","other","gain"))
for (suffix in c("","_separate","_disjoint")) {
  definitions <- rbind(definitions,
                       data.table(numerator = paste0(states[maturation[,1]], suffix),
                                  denominator = paste0(states[maturation[,2]], suffix)))
}
definitions[, n1 := lengths(groups)[numerator]]
definitions[, n0 := lengths(groups)[denominator]]
stopifnot(all(definitions$n1 > 0 & definitions$n0 > 0))

# 20e.3  Separate core counts from 501–2,000 bp flanks ----
# Subtract the smaller interval from the larger one before taking ratios.
# Both sets have the same window widths. The enrichment contrast compares
# log2 ratios between regions inside the same library, cancelling its depth.
library_ratios <- function(sample_info) {
  matrix <- readRDS(file.path(count_dir, paste0(sample_info$sample, ".rds")))
  means <- t(vapply(groups, function(idx) colMeans(matrix[idx, , drop = FALSE]), numeric(ncol(matrix))))
  colnames(means) <- colnames(matrix)
  specs <- rbindlist(lapply(methods, function(method) {
    inner <- means[, paste0(method, "_500")]
    flank <- means[, paste0(method, "_2000")] - inner
    copy(definitions)[, c("method", "a", "b", "c", "d") :=
                        list(method, inner[numerator], inner[denominator], flank[numerator], flank[denominator])]
  }))
  if (any(specs[, pmin(a,b,c,d)] <= 0)) stop("Nonpositive panel mean in ", sample_info$sample)
  specs[, core_ratio := log2(a / b)]
  specs[, flank_ratio := log2(c / d)]
  specs[, enrichment := log2((a / b) / (c / d))]
  long <- melt(specs, measure.vars = c("core_ratio","flank_ratio","enrichment"),
               variable.name = "metric", variable.factor = FALSE)
  cbind(sample_info[rep(1L, nrow(long)), .(sample, mark = assay, age, collection, sex, gt)], long)
}

# 20e.4  Fit the unadjusted, collection and collection-by-sex versions ----
# Samples are balanced within these blocks. The point estimates agree but
# the residual uncertainty and the possible label exchanges differ.
keys <- c("numerator","denominator","n1","n0","method","metric")
assay_results <- list()
for (tag in assays) {
  meta <- libraries[assay == tag]
  ratios <- rbindlist(lapply(seq_len(nrow(meta)), function(i) library_ratios(meta[i])))
  stopifnot(!anyDuplicated(ratios, by = c(keys, "sample")))
  ratios[, comparison := .GRP, by = keys]
  setorder(ratios, sample, comparison)
  panel <- ratios[sample == meta$sample[1], ..keys]
  values <- matrix(ratios$value, nrow = nrow(meta), byrow = TRUE)
  stopifnot(identical(meta$sample, unique(ratios$sample)))
  date_sex <- paste(meta$collection, meta$sex, sep = "_")
  fits <- list(unadjusted = contrast_libraries(values, meta$gt == "mut"),
               collection = contrast_libraries(values, meta$gt == "mut", meta$collection),
               collection_sex = contrast_libraries(values, meta$gt == "mut", date_sex))
  effects <- rbindlist(lapply(names(fits), function(k) cbind(panel, adjust = k, fits[[k]])))
  print(effects[numerator == "FrankLate" & denominator == "FrankEarly" & metric == "core_ratio" &
                adjust == "collection", .(method, delta, se, lo, hi, n_perm, p_perm)])
  ratios[, comparison := NULL]
  fwrite(ratios, file.path(out, paste0(tag, "_ratios.tsv.gz")), sep = "\t")
  fwrite(effects, file.path(out, paste0(tag, "_effects.tsv")), sep = "\t")
  assay_results[[tag]] <- effects
}

# 20e.5  Test the age change directly for acetylation ----
# ATAC has no early arm here. Subtract the P12 genotype effect from the adult
# H3K27ac effect on each matched definition, accounting for both variances.
if (all(c("H3K27acEarly","H3K27acLate") %in% assays)) {
  check_keys <- c(keys, "adjust")
  early_effects <- assay_results$H3K27acEarly
  adult_effects <- assay_results$H3K27acLate
  stopifnot(identical(early_effects[, ..check_keys], adult_effects[, ..check_keys]))
  interactions <- cbind(early_effects[, ..check_keys], early = early_effects$delta,
                        adult = adult_effects$delta, compare_ages(early_effects, adult_effects))
  print(interactions[numerator == "FrankLate" & denominator == "FrankEarly" & method == "unique" &
                     adjust == "collection" & metric == "core_ratio"])
  fwrite(interactions, file.path(out, "ac_interactions.tsv"), sep = "\t")
}
cat("Saved assigned sites, replicate ratios and models in", out, "\n")
