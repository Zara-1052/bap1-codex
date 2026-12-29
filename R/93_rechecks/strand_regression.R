# 93_rechecks/strand_regression.R
# Compare the observed plus-minus gap against six oriented sequence scores.
# Each screen and library is fitted separately. The second score pair uses
# the words 21 bp away to distinguish a local effect from nearby context.
make_directional_data <- function(observed, scores) {
  stopifnot(identical(scores$code, 0:4095), all(observed$paired),
            all(observed$plus_n > 0 & observed$minus_n > 0))
  local <- scores[observed$code + 1L, ]
  shifted <- scores[observed$shifted + 1L, ]
  data.frame(observed, word = local$word, word21 = shifted$word, A = local$A,
             B = local$B, TM = local$TM, D1 = local$D1, A21 = shifted$A, TM21 = shifted$TM)
}

# For one library and control assignment, return the measured A slope with
# all sites or with one named autosome set aside. Verify the fitted rank.
fit_strand_gap <- function(d, omit) {
  retained <- d[d$chrom != omit, ]
  fit <- lm(strand_gap ~ A + B + TM + D1 + A21 + TM21, data = retained, na.action = na.fail)
  if (fit$rank != 7L) {
    print(head(retained))
    stop("Rank deficiency with omission ", omit)
  }
  data.frame(drop = omit, n = nrow(retained), slope = unname(coef(fit)["A"]),
             residual_sd = sigma(fit), adj_r2 = summary(fit)$adj.r.squared)
}

# Weight libraries equally within genotype, and screens equally in the
# final estimate. Neither the four screens nor the chromosomes are mice.
library_slopes <- function(design) {
  design %>% group_by(lib, screen) %>% group_modify(function(d, key) {
    bind_rows(lapply(c("full", paste0("chr", 1:19)), function(omit) fit_strand_gap(d, omit)))
  }) %>% ungroup()
}
difference_in_slopes <- function(fits) {
  by_screen <- fits %>% group_by(drop, screen) %>%
    summarise(control = mean(slope[lib %in% c("flox1", "flox2")]),
              deletion = mean(slope[lib %in% c("del1", "del2")]),
              effect = deletion - control, .groups = "drop")
  by_chromosome <- by_screen %>% group_by(drop) %>% summarise(effect = mean(effect), .groups = "drop")
  interval <- genomic_interval(by_chromosome$effect[by_chromosome$drop == "full"],
                               by_chromosome$effect[by_chromosome$drop != "full"])
  list(screen = by_screen, chromosome = by_chromosome, interval = interval)
}
