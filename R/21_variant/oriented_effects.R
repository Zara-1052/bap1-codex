# 21_variant/oriented_effects.R
# Orientation, independent-library agreement and uncertainty by chromosome.

# The chromosome is the sampling unit. The original PCG64 generator is
# retained to recover the same multinomial assignments in the same order.
# The distribution, size, resampling arithmetic and quantiles are set in R.
chromosome_draws <- function() {
  rng <- reticulate::import("numpy", convert = FALSE)$random$default_rng(312974L)
  draws <- reticulate::py_to_r(rng$multinomial(19L, rep(1/19,19), size = 2000L))
  colnames(draws) <- chromosomes_mm10
  stopifnot(all(rowSums(draws) == 19L))
  draws
}
chromosome_totals <- function(x, chromosome) {
  number <- match(chromosome, chromosomes_mm10)
  stopifnot(!anyNA(number))
  sums <- rowsum(as.matrix(x), number, reorder = FALSE)
  full <- matrix(0, nrow = 19L, ncol = ncol(sums))
  full[as.integer(rownames(sums)), ] <- sums
  full
}
chromosome_intervals <- function(x, chromosome, draws, weight = rep(1, nrow(x))) {
  numerators <- chromosome_totals(x * weight, chromosome)
  denominators <- as.vector(draws %*% chromosome_totals(weight, chromosome))
  stopifnot(min(denominators) > 0)
  apply((draws %*% numerators) / denominators, 2L, quantile, probs = c(.025,.975),
        names = FALSE, type = 7L)
}

# Compare chromatin partitions or DNA batches. Unlike a conditional
# top-fifth contrast these correlations use every eligible pair in a panel.
split_agreement <- function(d, panel, b) {
  fields <- c(all_marks,dna_ends)
  values <- as.matrix(d[, c(paste0(fields,"_A"),paste0(fields,"_B"),fields), with=FALSE])
  pearson <- cor(values)
  ranks <- cor(apply(values,2L,rank,ties.method="average"))
  population_sd <- function(x) sqrt(mean((x - mean(x))^2))
  rows <- lapply(fields, function(k) {
    first <- paste0(k,"_A")
    second <- paste0(k,"_B")
    info <- list(reference = panel, band = b, n = nrow(d), assay = k,
                 split_r = pearson[first,second], split_rank = ranks[first,second],
                 full_sd = population_sd(values[,k]), half_A_sd = population_sd(values[,first]),
                 half_B_sd = population_sd(values[,second]),
                 half_diff_mean = mean(values[,first] - values[,second]))
    for (other in fields) {
      info[[paste0("r_",other)]] <- pearson[k,other]
      info[[paste0("rank_",other)]] <- ranks[k,other]
      info[[paste0("AB_",other)]] <- pearson[first,paste0(other,"_B")]
      info[[paste0("BA_",other)]] <- pearson[second,paste0(other,"_A")]
    }
    as.data.table(info)
  })
  rbindlist(rows)
}

# Greedily take the first full span and then the next non-overlapping one
# on each chromosome. The input remains in center ID order after selection.
separate_centers <- function(center, chromosome, b) {
  gap <- 2L * distance_bands$hi[b + 1L] + 1L
  keep <- rep(FALSE,length(center))
  for (ids in split(seq_along(center),chromosome)) {
    previous <- -gap
    for (i in ids[order(center[ids])]) {
      if (center[i] - previous >= gap) {
        keep[i] <- TRUE
        previous <- center[i]
      }
    }
  }
  keep
}

# Orient each site's observations toward the arm with the larger response
# in the training split. All selected values get one vote for the unweighted
# mean. Only the held-out column measures directional replication.
orient_toward_shift <- function(table, panel, b, population, selector, scores, draws,
                                held = NULL, fraction = .2) {
  cutoff <- quantile(abs(scores), 1 - fraction, type = 7L, names = FALSE)
  selected <- which(abs(scores) >= cutoff & abs(scores) > 0)
  stopifnot(length(selected) > 50L)
  orientation <- sign(scores[selected])
  needed <- unique(c(held, primary_marks, dna_ends))
  outcomes <- as.matrix(table[selected, ..needed]) * orientation
  intervals <- chromosome_intervals(outcomes, table$chrom[selected], draws)
  colnames(intervals) <- needed
  common <- data.table(reference = panel, band = b, population = population,
                       selector = selector, frac = fraction, threshold = cutoff, N = length(scores),
                       n = length(selected), right = sum(orientation > 0), score = mean(abs(scores[selected])),
                       chrom = uniqueN(table$chrom[selected]), atac = mean(outcomes[,"atac"]),
                       ac = mean(outcomes[,"ac"]), ub = mean(outcomes[,"ub"]))
  if (!is.null(held)) {
    validation <- outcomes[,held]
    common[, c("held_mean","held_lo","held_hi","held_pos","held_neg") :=
             list(mean(validation),intervals[1,held],intervals[2,held],sum(validation > 0),sum(validation < 0))]
  }
  results <- lapply(dna_ends, function(k) {
    per_pool <- as.matrix(table[selected, paste0(k,"_y",0:7), with=FALSE])
    oriented <- colMeans(per_pool * orientation)
    paired <- oriented[5:8] - oriented[1:4]
    width <- qt(.975,3) * sd(paired) / 2
    y <- outcomes[,k]
    if (abs(mean(y) - mean(paired)) > 2e-6) stop("Check batch contrast for ", k)
    cbind(common, data.table(outcome = k, effect = mean(paired), low = mean(paired) - width,
                            high = mean(paired) + width, B1 = mean(paired[c(1,3)]),
                            B2 = mean(paired[c(2,4)]), min4 = min(paired), max4 = max(paired)),
          as.data.table(as.list(setNames(oriented,paste0("y",0:7)))),
          data.table(chrlo = intervals[1,k], chrhi = intervals[2,k], median = median(y),
                     pos = sum(y > 1e-5), neg = sum(y < -1e-5),
                     early = mean(table[[paste0("e_",k)]][selected] * orientation),
                     broad = mean(table[[paste0(k,"_broad")]][selected]),
                     oriented_ctrl = mean(table[[paste0(k,"_ctrl")]][selected] * orientation)))
  })
  rbindlist(results)
}

# The broad panel tests all primary marks and both split assignments.
# Alternative offsets and the larger panel of marks were assessed at
# lineage centers only. A split-difference selector is an internal control.
orientation_panel <- function(d, panel, b, population, draws) {
  selected <- list()
  for (k in primary_marks) {
    for (split in c("A","B")) {
      name <- paste0(k,"_",split)
      hold <- paste0(k,"_",ifelse(split == "A","B","A"))
      selected[[name]] <- orient_toward_shift(d,panel,b,population,name,d[[name]],draws,hold)
      if (population == "all" && panel == "lineage") {
        for (suffix in c("_linear","_pc1")) {
          key <- paste0(name,suffix)
          selected[[key]] <- orient_toward_shift(d,panel,b,population,key,d[[key]],draws,paste0(hold,suffix))
        }
        selected[[paste0(name,"full")]] <- orient_toward_shift(d,panel,b,population,name,d[[name]],
                                                               draws,hold,fraction=1)
      }
    }
    if (population == "all") {
      selected[[k]] <- orient_toward_shift(d,panel,b,population,k,d[[k]],draws)
      placebo <- single_precision(d[[paste0(k,"_A")]] - d[[paste0(k,"_B")]])
      key <- paste0(k,"_split_difference")
      selected[[key]] <- orient_toward_shift(d,panel,b,population,key,placebo,draws)
    }
  }
  if (population == "all" && panel == "lineage") {
    for (k in setdiff(all_marks,primary_marks)) {
      for (part in c("A","B")) {
        name <- paste0(k,"_",part)
        held <- paste0(k,"_",ifelse(part == "A","B","A"))
        selected[[name]] <- orient_toward_shift(d,panel,b,population,name,d[[name]],draws,held)
      }
    }
  }
  rbindlist(selected,fill = TRUE)
}
