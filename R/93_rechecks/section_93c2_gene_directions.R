# 93_rechecks/section_93c2_gene_directions.R
# Which genes change direction when the 36 assignments carry unequal weights?
# Unit    An adult high-minus-low response for a gene or one assignment
# Inputs  93c1 paired changes, 45a pool identities, 48g per-gene contrast table
# Outputs 93_rechecks/tables/inside/ with assignment, gene and chromosome comparisons
# From research/R run   Rscript 93_rechecks/section_93c2_gene_directions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("93_rechecks/pool_comparisons.R")
out <- "93_rechecks/tables/inside"
observations <- read.delim(file.path(out, "pool_changes.tsv.gz"))
genes <- read.delim("48_inside_genes/connected/primary_per_gene.tsv.gz")
pairs <- pool_pairs(read.delim("45_acquisition/tables/libraries.tsv"))
chromosomes <- paste0("chr", 1:19)
stages <- list(adult = pairs$stage == "adult", adult_b1 = pairs$stage == "adult" & pairs$fold == 1L,
               adult_b2 = pairs$stage == "adult" & pairs$fold == 2L, P12 = pairs$stage == "P12")
stopifnot(!anyDuplicated(genes$id), setequal(genes$id, observations$id),
          !anyDuplicated(observations[c("form", "id", "split")]))
for (stage in names(stages))
  observations[[stage]] <- rowMeans(observations[pairs$pair[stages[[stage]]]])
stopifnot(max(abs(observations$adult - (observations$adult_high - observations$adult_low))) < 1e-12)

# 93c2.1  Hold the gene roster fixed and vary only how assignments are averaged
# The first review counted a gene once after averaging its assignments
# equally. The follow-up gave more influence to assignments on which that
# gene carried more weight. Each assignment first renormalized after filtering.
directions <- observations %>% group_by(id, name, chrom, form) %>%
  summarise(assignments = n(), equal = mean(adult),
            reweighted = weighted.mean(adult, split_weight),
            pooled = weighted.mean(adult, weight),
            changed_by_weights = sign(equal) != sign(reweighted),
            changed_by_normalization = sign(reweighted) != sign(pooled), .groups = "drop")
# Chapter 48g first averages the chromatin weights, then does one
# normalization across all surviving genes. Record this version too.
for (f in c("T", "M", "H", "S")) {
  k <- directions$form == f
  label <- if (f == "S") "share" else f
  directions$from_48g[k] <- genes[[paste0("adult_", label)]][match(directions$id[k], genes$id)]
}
count_directions <- function(field) {
  directions %>% group_by(form) %>% summarise(method = field, genes = n(),
    positive = sum(.data[[field]] > 0), negative = sum(.data[[field]] < 0),
    tied = sum(.data[[field]] == 0), .groups = "drop")
}
counts <- bind_rows(lapply(c("equal", "reweighted", "pooled", "from_48g"), count_directions))
print(counts)
flips <- filter(directions, changed_by_weights | changed_by_normalization)
print(count(flips, form, changed_by_weights, changed_by_normalization))
write_precise(counts, file.path(out, "gene_counts.tsv"))
write_precise(directions, file.path(out, "directions.tsv.gz"))
write_precise(flips, file.path(out, "direction_changes.tsv"))

# 93c2.2  Follow the assignments for one gene whose sign depends on weighting
example <- flips %>% filter(form == "S", changed_by_weights) %>%
  arrange(desc(abs(equal - reweighted))) %>% slice_head(n = 1)
if (!nrow(example)) example <- slice_head(filter(directions, form == "S"), n = 1)
trace <- observations %>% filter(id == example$id, form == "S") %>%
  transmute(id, name, split, high, low, share_change = adult,
            equal = 1 / n(), reweighted = split_weight / sum(split_weight),
            pooled = weight / sum(weight))
print(example)
print(head(arrange(trace, desc(reweighted))))
write_precise(trace, file.path(out, "example_directions.tsv"))

# 93c2.3  Average within each assignment, then across the 36 assignments
# A chromosome omission reduces the total available weight by a different
# amount for each assignment. The review normalized each one separately.
assignment_means <- function(drop) {
  observations %>% filter(chrom != drop) %>% group_by(form, split) %>%
    summarise(drop = drop, mass = sum(split_weight),
              across(c(adult_high, adult_low, all_of(names(stages))),
                     ~ weighted.mean(.x, split_weight)), .groups = "drop")
}
by_assignment <- bind_rows(lapply(c("full", chromosomes), assignment_means))
by_chromosome <- by_assignment %>% group_by(drop, form) %>%
  summarise(assignments = n(), across(c(adult_high, adult_low, all_of(names(stages))), mean),
            .groups = "drop")
stopifnot(all(by_chromosome$assignments == 36L))
print(filter(by_chromosome, drop == "full"))
write_precise(by_assignment, file.path(out, "assignment_means.tsv.gz"))
write_precise(by_chromosome, file.path(out, "assignment_omissions.tsv"))
review <- list()
for (f in c("T", "M", "H", "S")) {
  values <- filter(by_chromosome, form == f)
  adult <- genomic_interval(values$adult[values$drop == "full"], values$adult[values$drop != "full"])
  splits <- values[values$drop == "full", c("adult_b1", "adult_b2", "P12")]
  review[[f]] <- bind_rows(cbind(set = "adult", adult),
                            data.frame(set = names(splits), estimate = as.numeric(splits[1, ])))
}
estimates <- bind_rows(review, .id = "form")
write_precise(estimates, file.path(out, "assignment_estimates.tsv"))

# 93c2.4  Recover the follow-up calculation starting at the 48g gene table
# The two sides assign the same total mass to each gene. Use that mass
# on the per-gene estimate and renormalize only after each chromosome deletion.
stopifnot(max(abs(genes$high - genes$low)) < 1e-10)
omissions <- list()
for (f in c("T", "M", "H", "share")) {
  value <- genes[[paste0("adult_", f)]]
  omissions[[f]] <- bind_rows(lapply(c("full", chromosomes), function(drop) {
    keep <- genes$chrom != drop
    data.frame(drop, genes = sum(keep), mass = sum(genes$high[keep]),
               estimate = weighted.mean(value[keep], genes$high[keep]),
               n_pos = sum(value[keep] > 0), n_neg = sum(value[keep] < 0))
  }))
}
by_gene <- bind_rows(omissions, .id = "form")
follow_up <- by_gene %>% group_by(form) %>%
  group_modify(function(x, key) {
    z <- filter(x, drop == "full")
    cbind(select(z, genes, n_pos, n_neg), genomic_interval(z$estimate, x$estimate[x$drop != "full"]))
  }) %>% ungroup()
print(follow_up)
contrast <- estimates %>% filter(set == "adult") %>%
  mutate(form = if_else(form == "S", "share", form)) %>%
  left_join(follow_up, by = "form", relationship = "one-to-one", suffix = c("_review", "_gene")) %>%
  mutate(difference = estimate_review - estimate_gene,
         exclusion_changed = (lo_review > 0) != (lo_gene > 0) | (hi_review < 0) != (hi_gene < 0))
print(contrast %>% select(form, estimate_review, estimate_gene, difference, exclusion_changed))
write_precise(by_gene, file.path(out, "gene_omissions.tsv"))
write_precise(follow_up, file.path(out, "gene_estimates.tsv"))
write_precise(contrast, file.path(out, "normalization_effect.tsv"))
cat("Saved assignment and gene reductions in", out, "\n")
