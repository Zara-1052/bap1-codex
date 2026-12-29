# 20_fragments/section_20g_markers.R
# Does the apparent shift depend on which normal study defines a late site?
# Unit: high versus low weighted fragment means within a single library.
# Inputs: 20d counts, 20f identity map and normal rankings and weights
# supplied by the nuclear study for exactly the same loci.
# Outputs: tables/marker_weights.rds, history_frag_libraries.tsv.gz,
# history_frag.tsv.gz and excluded_libraries.tsv.
# Working directory: research/R
# Rscript 20_fragments/section_20g_markers.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("20_fragments/library_contrasts.R")
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
count_dir <- Sys.getenv("BAP1_SITE_DIRECTORY",file.path(out,"site_counts"))
normal <- "../investigations/nuclear/results"
panels <- readRDS(file.path(count_dir, "panels.rds"))
sites <- panels$sites
libraries <- fread(file.path(count_dir, "libraries.tsv"))
assays <- c("H3K27acEarly","H3K27acLate","ATAC")
mapping <- rbindlist(lapply(assays, function(tag) {
  fread(file.path(out, paste0(tag, "_mapping.tsv")))[, .(sample, track, arm, same_date)]
}))
stopifnot(!anyDuplicated(mapping$sample), !anyDuplicated(mapping$track), all(mapping$same_date),
          setequal(mapping$sample, libraries$sample))
samples <- merge(libraries, mapping, by = "sample")
setnames(samples, "collection", "collection_date")

# 20g.1  Preserve the normal populations rather than selecting them again ----
# Detection uses a gain or loss of a peak. The quantitative comparison
# uses extreme fifths on the same starting population. A score of zero
# belongs to neither extreme. Give every selected site equal weight.
normal_weights <- function(source) {
  groups <- as.data.table(read_parquet(file.path(normal, paste0("normal_", source, "_groups.parquet"))))
  scores <- fread(file.path(normal, paste0("normal_", source, "_scores.tsv.gz")))
  stopifnot(!anyDuplicated(scores$source_index))
  chosen <- groups[reference %in% c("Frank","Zhao","Laas","original") &
                   rule %in% c("quintiles","detection")]
  order_check <- chosen[, .(aligned = .N == nrow(scores) && all(chrom == scores$chrom) &&
                            all(center == scores$center) && all(source_index == scores$source_index)),
                         by = .(reference, rule)]
  if (!all(order_check$aligned)) stop("Unexpected normal scores in ", source)
  chosen[, .(chrom, center, source_index, model = rule, chrom_split = -1L, dna_split = -1L,
              high = (value > 0) / sum(value > 0), low = (value < 0) / sum(value < 0)),
         by = .(panel, reference, rule)][, rule := NULL][]
}
frank <- normal_weights("frank")
lineage <- normal_weights("lineage")

# Conditional versions balance measured covariates and the other study's
# score at fixed lineage sites. The split analysis additionally uses Bap1
# controls. Withhold that arm from the fragment comparison.
history <- as.data.table(read_parquet(file.path(normal, "history_weights.parquet")))
conditional <- history[model %in% c("raw","all_measured","third_chromatin"),
                       .(panel = "lineage", reference = target, chrom, center, source_index,
                         model = paste0("conditional_", model), chrom_split = -1L, dna_split = -1L,
                         high = w_high, low = w_low)]
splits <- as.data.table(read_parquet(file.path(normal, "temporal_split_weights.parquet")))
held_out <- splits[model == "study_both",
                   .(panel = "lineage", reference = target, chrom, center, source_index,
                     model, chrom_split = c, dna_split = h, high, low)]
weights <- rbindlist(list(frank, lineage, conditional, held_out), use.names = TRUE)
keys <- c("panel","model","chrom_split","dna_split","reference")
weights[, group := .GRP, by = keys]
weights[, count_row := which(sites$source == panel[1])[source_index + 1L], by = panel]
positions <- sites[weights$count_row]
stopifnot(all(weights$center == positions$center), all(weights$chrom == positions$chrom),
          !anyDuplicated(weights, by = c("group","source_index")),
          all(weights$high * weights$low == 0), all(weights$high >= 0), all(weights$low >= 0))
support <- weights[, .(n = .N, n_high = sum(high > 0), n_low = sum(low > 0),
                       w_high = sum(high), w_low = sum(low)), by = keys]
print(support)
stopifnot(all(abs(support$w_high - 1) < 1e-6), all(abs(support$w_low - 1) < 1e-6))
saveRDS(weights, file.path(out, "marker_weights.rds"))

# 20g.2  Inspect a single P12 library before pooling ----
# High and low are weighted mean fragments per window. A ratio of sums
# would instead reflect how many sites were assigned to each group.
first <- samples[assay == "H3K27acEarly" & gt == "ctrl"][1]
example <- readRDS(file.path(count_dir, paste0(first$sample, ".rds")))
normal_loci <- weights[panel == "frank" & reference == "Frank" & model == "quintiles"]
counts <- example[normal_loci$count_row, "unique_500"]
higher <- sum(counts * normal_loci$high)
lower <- sum(counts * normal_loci$low)
cat(first$sample, "Frank fifths", higher, lower, "log2 ratio", log2(higher / lower), "\n")

# Each weight group uses one set of loci across all eighteen combinations
# of midpoint filter and window size. Exclude assigned training libraries.
frames <- split(weights, by = "group", keep.by = TRUE)
exclusions <- unique(held_out[, .(chrom_split, dna_split, reference)])
excluded_libraries <- merge(exclusions, samples, by.x = "chrom_split", by.y = "arm", allow.cartesian = TRUE)
fwrite(excluded_libraries, file.path(out, "excluded_libraries.tsv"), sep = "\t")

weighted_ratios <- function(library) {
  observed <- readRDS(file.path(count_dir, paste0(library$sample, ".rds")))
  methods <- sub("_[0-9]+$", "", colnames(observed))
  widths <- as.integer(sub("^.*_", "", colnames(observed)))
  use <- vapply(frames, function(w) w$chrom_split[1] != library$arm, logical(1))
  values <- rbindlist(lapply(frames[use], function(w) {
    means <- crossprod(cbind(w$high,w$low), observed[w$count_row, , drop = FALSE])
    stopifnot(all(means > 0))
    data.table(panel = w$panel[1], reference = w$reference[1], model = w$model[1],
               chrom_split = w$chrom_split[1], dna_split = w$dna_split[1], method = methods,
               width = widths, high = means[1,], low = means[2,], value = log2(means[1,] / means[2,]))
  }))
  cbind(library[rep(1L, nrow(values)), .(sample, stage, collection_date, sex, gt, assay, track, arm)], values)
}
ratios <- rbindlist(lapply(seq_len(nrow(samples)), function(i) weighted_ratios(samples[i])))
fwrite(ratios, file.path(out, "history_frag_libraries.tsv.gz"), sep = "\t")

# 20g.3  Compare the two normal age scores in each same preparation ----
# Subtract the Zhao log ratio from the Frank log ratio before fitting
# a genotype effect. This comparison preserves the within-library pairing.
by_site <- c("panel","model","chrom_split","dna_split","method","width")
by_sample <- c(by_site, "sample")
frank_values <- ratios[reference == "Frank"]
zhao_values <- ratios[reference == "Zhao"]
stopifnot(!anyDuplicated(frank_values, by = by_sample), !anyDuplicated(zhao_values, by = by_sample),
          nrow(frank_values) == nrow(zhao_values))
direct <- merge(frank_values, zhao_values[, c(by_sample,"value"), with = FALSE], by = by_sample)
stopifnot(nrow(direct) == nrow(frank_values))
direct[, c("reference","value","high","low") := list("Frank_minus_Zhao", value.x - value.y, NA_real_, NA_real_)]
direct[, c("value.x", "value.y") := NULL]
scores <- rbind(ratios, direct, use.names = TRUE)
comparison <- c(by_site,"reference")
stopifnot(!anyDuplicated(scores, by = c(comparison,"sample")))
effects <- scores[, contrast_libraries(value, gt == "mut", collection_date), by = c(comparison,"assay")]

# Compare the same contrast between cohorts. ATAC contributes an adult
# estimate and stays out of the acetylation interaction.
early <- effects[assay == "H3K27acEarly"]
adult <- effects[assay == "H3K27acLate"]
setorderv(early, comparison)
setorderv(adult, comparison)
stopifnot(identical(early[, ..comparison], adult[, ..comparison]))
interaction <- cbind(early[, ..comparison], assay = "interaction", compare_ages(early, adult))
history_effects <- rbind(effects, interaction, fill = TRUE)
print(history_effects[method == "unique" & width == 500L & chrom_split == -1L &
                      assay == "H3K27acLate", .(panel, reference, model, delta, lo, hi)])
fwrite(history_effects, file.path(out, "history_frag.tsv.gz"), sep = "\t", na = "NA")
cat("Saved normal weights, library ratios and contrasts in", out, "\n")
