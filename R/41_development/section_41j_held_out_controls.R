# 41_development/section_41j_held_out_controls.R
# Do late and early loci change differently at similar control signal?
# Unit: an external site for weighting, a disjoint control or mutant library
# for evaluation. Splits reuse libraries and are not independent replicates.
# Inputs: 41g site sets, 41i H3K27ac transforms, 02a library labels.
# Outputs: 41_development/tables/ac_holdout{,_all,_support}.tsv,
# ac_match_weights.tsv.gz and ac_training.rds.
# Working directory: research/R
# Rscript 41_development/section_41j_held_out_controls.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/quantile_bins.R")
source("shared/precision.R")
tables <- "41_development/tables"
ac <- filter(primary_tracks(), mark == "ac")
sets <- readRDS(file.path(tables, "frank/sets.rds"))
sets <- sets[c("AC","AC_bothDHS","AC_noZic","DHS","Zic","Zic_neitherAC",
               "AC_sameDHS","AC_bothCulture","AC_noCTCF")]
scores <- readRDS(file.path(tables,"ac_scales.rds"))
n_bins <- c(1L,10L,50L,100L)
stopifnot(identical(colnames(scores$raw_ratio), ac$track))
data.table::setDTthreads(2)

# 1. Train on two controls, one per batch when both are present. All other
# controls and every mutant are held out. Keep each possible split.
training_pairs <- function(age) {
  control <- which(ac$stage == age & ac$condition == "ctrl")
  pairs <- combn(control, 2L, simplify = FALSE)
  if (n_distinct(ac$batch[control]) > 1L)
    pairs <- Filter(function(i) n_distinct(ac$batch[i]) == 2L, pairs)
  pairs
}
training <- setNames(lapply(c("P12","adult"), training_pairs), c("P12","adult"))
print(lapply(training, function(z) lapply(z, function(i) ac$track[i])))
saveRDS(training, file.path(tables, "ac_training.rds"))

# 2. In a stratum of late fraction p, early sites have weight p and late
# sites have weight 1-p. A stratum containing one class receives zero mass.
overlap_weights <- function(training_mean, late, number) {
  bin <- quantile_bins(training_mean, number)
  stopifnot(!anyNA(bin))
  p <- tabulate(bin[late], nbins = max(bin)) / tabulate(bin)
  early_w <- ifelse(late, 0, p[bin])
  late_w <- ifelse(late, 1 - p[bin], 0)
  weights <- cbind(early = early_w / sum(early_w), late = late_w / sum(late_w))
  mass <- rowsum(weights, bin)
  stopifnot(max(abs(mass[,1] - mass[,2])) < 1e-10)
  weights
}
rows <- c(sets$AC$early, sets$AC$late)
late <- rows %in% sets$AC$late
train <- training$P12[[1]]
example <- rowMeans(scores$raw_ratio[rows, train])
weights <- overlap_weights(example, late, 50L)
print(head(data.frame(row = rows, late, example, weights)))
cat("Weighted training gap", sum((weights[,2] - weights[,1]) * example), "\n")

# 3. Apply fixed weights to the untransformed signal or the three alternative
# scales. Ratio of means and mean difference answer distinct questions.
holdout <- function(pair, age, split, number, name) {
  rows <- c(pair$early, pair$late)
  late <- rows %in% pair$late
  train <- training[[age]][[split]]
  ctrl <- setdiff(which(ac$condition == "ctrl" & ac$stage == age), train)
  mut <- which(ac$condition == "mut" & ac$stage == age)
  x <- scores$raw_ratio[rows, ]
  training_mean <- rowMeans(x[,train])
  w <- overlap_weights(training_mean, late, number)
  means <- crossprod(w, x)
  header <- data.frame(subset = name, stage = age, split = split - 1L, n_bins = number)
  support <- data.frame(header, train = paste(ac$track[train], collapse = ","),
    ctrl = paste(ac$track[ctrl], collapse = ","), n_early = length(pair$early), n_late = length(pair$late),
    ess_early = 1 / sum(w[,1]^2), ess_late = 1 / sum(w[,2]^2),
    train_gap = sum((w[,2] - w[,1]) * training_mean), wt_gap = mean(means[2,ctrl] - means[1,ctrl]))
  differences <- lapply(names(scores), function(method) {
    if (method == "raw_ratio") {
      contrast <- log2(means[2, ] / means[1, ])
    } else {
      transformed <- crossprod(w, scores[[method]][rows, ])
      contrast <- transformed[2, ] - transformed[1, ]
    }
    wt <- mean(contrast[ctrl])
    ko <- mean(contrast[mut])
    data.frame(header, method, wt, mut = ko, delta = ko - wt, wt_train = mean(contrast[train]),
               min_mut = min(contrast[mut]), max_mut = max(contrast[mut]))
  })
  assignment <- NULL
  if (name == "AC" && number == 50L)
    assignment <- data.frame(anchor = rows - 1L, stage = age, split = split - 1L,
                             late = as.integer(late), weight = rowSums(w))
  list(support = support, differences = bind_rows(differences), assignment = assignment)
}

# 4. Report the range over splits. It describes sensitivity to the training
# libraries and does not provide a sampling interval.
splits <- list()
for (name in names(sets)) {
  cat(name, "\n")
  for (age in names(training)) {
    for (k in seq_along(training[[age]])) {
      for (q in n_bins) splits[[length(splits)+1L]] <- holdout(sets[[name]], age, k, q, name)
    }
  }
}
evaluations <- bind_rows(lapply(splits, "[[", "differences"))
support <- bind_rows(lapply(splits, "[[", "support"))
assignment <- bind_rows(lapply(splits, "[[", "assignment"))
summary <- evaluations %>% group_by(subset, n_bins, stage, method) %>%
  summarise(minimum = min(delta), maximum = max(delta), wt = mean(wt), mut = mean(mut),
            delta = mean(delta), folds = n(), .groups = "drop")
print(filter(summary, subset == "AC", method == "raw_ratio"))
write_precise(support, file.path(tables,"ac_holdout_support.tsv"))
write_precise(evaluations, file.path(tables,"ac_holdout_all.tsv"))
write_precise(summary, file.path(tables,"ac_holdout.tsv"))
write_precise(assignment, file.path(tables,"ac_match_weights.tsv.gz"))
cat("Saved assignments, effective sample sizes and held-out differences in", tables, "\n")
