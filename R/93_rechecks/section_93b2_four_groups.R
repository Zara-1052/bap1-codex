# 93_rechecks/section_93b2_four_groups.R
# Do the four adult pool pairs all show more 5hmCG gain in the high-high arm?
# Unit    A paired mutant minus control percentage difference at a landmark
# Inputs  45a pools, 48b regional percentages, 49c weights, 93b1 cumulative window means
# Outputs 93_rechecks/tables/four/ with trial weights, individual pool effects and intervals
# From research/R run   Rscript 93_rechecks/section_93b2_four_groups.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("93_rechecks/pool_comparisons.R")
regions <- readRDS("48_inside_genes/connected_regions/four_dna.rds")
counts <- read.delim("93_rechecks/tables/sites/window_cumulative.tsv.gz")
weights_dir <- "49_four_dna/connected/fits"
pairs <- pool_pairs(read.delim("45_acquisition/tables/libraries.tsv"))
out <- "93_rechecks/tables/four"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
arms <- c("lowM_lowK", "lowM_highK", "highM_lowK", "highM_highK")
chromosomes <- paste0("chr", 1:19)

# 93b2.1  Balance two adult controls and evaluate the other batch
# M and K name the H3K27me1 and H3K36me2 responses in these group labels.
# The DNA columns M and H mean 5mCG and 5hmCG. Take the adult female pair
# from batch 1. Its comparison uses weights balanced on batch 2 controls.
print(pairs)
adult_female <- filter(pairs, stage == "adult", fold == 1, sex == "female")
balanced <- readRDS(file.path(weights_dir, "main_dna_weights.rds")) %>%
  filter(policy == "all", train == 2L)
example <- counts %>%
  select(landmark, chrom, start, end, n, H8, H12) %>%
  left_join(balanced, by = "landmark", relationship = "one-to-one") %>%
  mutate(change = H12 - H8,
         high_contribution = change * highM_highK / sum(highM_highK),
         low_contribution = change * lowM_lowK / sum(lowM_lowK))
stopifnot(adult_female$offset_control == 8, adult_female$offset_mutant == 12, !anyNA(example))
one_pair <- sum(example$high_contribution) - sum(example$low_contribution)
cat("Batch 1 female, additional 5hmCG change in the high-high group", one_pair, "points\n")
print(head(arrange(example, desc(abs(high_contribution - low_contribution)))))
write_precise(example, file.path(out, "female_b1_H.tsv.gz"))

# 93b2.2  Name all four contrasts before estimating them
# The concordant arms change together. The discordant comparison subtracts
# high me1, low K36me2 from low me1, high K36me2. Marginals use both halves.
coefficients <- rbind(concordant = c(-1, 0, 0, 1),
                      discordant = c(0, 1, -1, 0),
                      K_marginal = c(-0.5, 0.5, -0.5, 0.5),
                      me1_marginal = c(-0.5, -0.5, 0.5, 0.5))
colnames(coefficients) <- arms
print(coefficients)

# The regional audit assessed all four contrasts but reported genomic
# intervals only for adult concordance and discordance. On the independently
# recounted windows the follow-up reported concordance at both ages.
scopes <- list(window = filter(regions, scope == "window"),
               distant_body = filter(regions, scope == "distant_body"),
               recounted = counts)
choices <- data.frame(scope = c("window", "window", "distant_body", "recounted", "recounted"),
                      file = c("main", "main", "remote", "main", "main"),
                      scheme = c("original", "dna", "dna", "original", "dna"))
# Only the main panel has an original-weight fit in this comparison.
print(choices)

# 93b2.3  Apply the matched weights to one mutant minus control comparison
# Keep the evaluation pool outside the matching fold. Each omitted chromosome
# loses its entire contribution before renormalizing each arm separately.
pair_effects <- function(sites, fits, pair, scheme, form, scope) {
  train <- if (scheme == "original") 1L else 3L - pair$fold
  f <- fits[fits$train == train, ]
  stopifnot(!anyDuplicated(f$landmark), !anyDuplicated(sites$landmark),
            setequal(sites$landmark, f$landmark))
  weights <- as.matrix(f[match(sites$landmark, f$landmark), arms])
  change <- sites[[paste0(form, pair$offset_mutant)]] - sites[[paste0(form, pair$offset_control)]]
  if (anyNA(change)) {
    print(sites[which(is.na(change))[1L], ])
    stop("Missing observations require distinguishing the two reviews' denominators")
  }
  stopifnot(all(weights >= 0), all(is.finite(weights)))
  groups <- if (scope == "recounted") "concordant" else rownames(coefficients)
  intervals <- if (scope == "recounted") groups else if (pair$stage == "adult")
    c("concordant", "discordant") else character()
  omitted <- if (length(intervals)) c("full", chromosomes) else "full"
  rows <- lapply(omitted, function(drop) {
    keep <- sites$chrom != drop
    mass <- colSums(weights[keep, , drop = FALSE])
    stopifnot(all(mass > 0))
    arm_changes <- colSums(weights[keep, , drop = FALSE] * change[keep]) / mass
    requested <- if (drop == "full") groups else intervals
    difference <- coefficients[requested, , drop = FALSE] %*% arm_changes
    data.frame(drop = drop, contrast = requested, value = as.numeric(difference),
               as.list(arm_changes), check.names = FALSE)
  })
  bind_rows(rows) %>% mutate(scope = scope, scheme = scheme, form = form, train = train,
    age = pair$stage, sex = pair$sex, fold = pair$fold, pair = pair$pair, n = nrow(sites))
}

# 93b2.4  Evaluate original and DNA-balanced weights on the same pools
pool_results <- selected_rows <- list()
for (i in seq_len(nrow(choices))) {
  trial <- choices[i, ]
  file <- paste0(trial$file, "_", trial$scheme, "_weights.rds")
  fit <- readRDS(file.path(weights_dir, file)) %>% filter(policy == "all")
  source <- scopes[[trial$scope]]
  selected_rows[[i]] <- source %>% transmute(landmark, chrom, n, scope = trial$scope,
    scheme = trial$scheme, selected = landmark %in% fit$landmark)
  selected <- source[selected_rows[[i]]$selected, ]
  cat(trial$scope, trial$scheme, nrow(selected), "used,", nrow(source) - nrow(selected), "excluded\n")
  for (form in c("T", "M", "H")) for (j in seq_len(nrow(pairs))) {
    pool_results[[length(pool_results) + 1L]] <-
      pair_effects(selected, fit, pairs[j, ], trial$scheme, form, trial$scope)
  }
}
effects <- bind_rows(pool_results)
tested <- effects %>% filter(drop == "full")
stopifnot(all(tested$train[tested$scheme == "dna"] != tested$fold[tested$scheme == "dna"]))

# 93b2.5  Average pairs equally and show the batch split
means <- effects %>% group_by(scope, n, scheme, age, form, contrast, drop) %>%
  summarise(pairs = n_distinct(pair), effect = mean(value), .groups = "drop")
stopifnot(all(means$pairs == 4L))
summaries <- means %>% group_by(scope, n, scheme, age, form, contrast) %>%
  group_modify(function(x, keys) {
    full <- x$effect[x$drop == "full"]
    if (nrow(x) == 1L) return(data.frame(estimate = full, se = NA_real_, lo = NA_real_, hi = NA_real_))
    genomic_interval(full, x$effect[x$drop != "full"])
  }) %>% ungroup()
batch <- tested %>% filter(age == "adult", form == "H", contrast == "concordant") %>%
  group_by(scope, scheme, fold) %>% summarise(female = value[sex == "female"],
    male = value[sex == "male"], average = mean(value), .groups = "drop")
print(batch)
print(filter(summaries, contrast == "concordant", form == "H"))
stopifnot(abs(filter(batch, scope == "recounted", scheme == "dna", fold == 1)$female - one_pair) < 1e-12)
write_precise(pairs, file.path(out, "pools.tsv"))
write_precise(bind_rows(selected_rows), file.path(out, "landmarks.tsv.gz"))
write_precise(effects, file.path(out, "contrasts_by_pool.tsv.gz"))
write_precise(means, file.path(out, "chromosome_estimates.tsv.gz"))
write_precise(batch, file.path(out, "adult_batches.tsv"))
write_precise(summaries, file.path(out, "estimates.tsv"))
cat("Saved pooled and pair-level estimates in", out, "\n")
