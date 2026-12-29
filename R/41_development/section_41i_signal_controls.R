# 41_development/section_41i_signal_controls.R
# Does a broad change in signal or a few extreme peaks explain the ratio?
# Unit: the early and late site contrast within one H3K27ac library.
# Inputs: 02a track metadata, 41e grouped sites, 41f signals and 41g sets.
# Outputs: 41_development/tables/ac_sensitivity{,_libraries}.tsv,
# ac_scales.rds with window signals and ranks for held-out comparisons.
# Working directory: research/R
# Rscript 41_development/section_41i_signal_controls.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "41_development/tables"
folder <- file.path(tables, "frank")
ac <- filter(primary_tracks(), mark == "ac")
anchors <- readRDS(file.path(folder, "anchors.rds"))
sets <- readRDS(file.path(folder, "sets.rds"))
selected <- c("AC","AC_bothDHS","AC_noZic","DHS","Zic","Zic_neitherAC",
              "AC_sameDHS","AC_bothCulture","AC_noCTCF")
sets <- sets[selected]
signal <- function(window) {
  x <- readRDS(file.path(folder, paste0(window,".rds")))
  stopifnot(all(x$index_anchor == seq_len(nrow(anchors)) - 1L))
  as.matrix(x[ac$track])
}

# 1. The two outer arms each span 8,000 bases. Remove the 4,001 inner
# bases before averaging background signal, leaving offsets 2,001–10,000.
near <- signal("near")
background <- (20001 * signal("regional") - 4001 * signal("local")) / 16000
stopifnot(min(background) > -1e-6)
log_ratio <- function(x, pair) {
  log2(colMeans(x[pair$late, , drop = FALSE]) / colMeans(x[pair$early, , drop = FALSE]))
}
central <- log_ratio(near, sets$AC)
outer <- log_ratio(background, sets$AC)
print(data.frame(central, outer, local_enrichment = central - outer))

# 2. Winsorization uses only clean sites to set each cap. Percentiles
# use all mapped positions, including sites excluded from the contrast.
cap <- apply(near[anchors$clean, ], 2, quantile, probs = .99, names = FALSE)
capped <- sweep(near, 2, cap, pmin)
q <- apply(near, 2, rank, ties.method = "average") / nrow(near)
scores <- list(raw_ratio = near, rank = 100 * q, log = log2(.25 + near),
               inverse_normal = qnorm(q * nrow(q) / (nrow(q) + 1)))
saveRDS(scores, file.path(tables, "ac_scales.rds"))

# 3. Compare subtraction before taking logs with adjustment on the log scale.
# Only positive mean excesses have a meaningful log ratio. The original
# calculation formed the ratio before testing finiteness. Check both signs.
sensitivity <- function(pair) {
  early <- pair$early
  late <- pair$late
  raw <- log_ratio(near, pair)
  bg <- log_ratio(background, pair)
  excess <- near - background
  a <- colMeans(excess[early, ])
  b <- colMeans(excess[late, ])
  if (any(a <= 0 & b <= 0)) stop("Two nonpositive excesses for ", names(a)[which(a <= 0 & b <= 0)[1]])
  tests <- list(raw_ratio = raw, background_only = bg, local_enrichment = raw - bg,
                winsor99 = log_ratio(capped, pair))
  if (all(a > 0 & b > 0)) tests$subtract_background <- log2(b / a)
  for (method in c("rank","log","inverse_normal")) {
    x <- scores[[method]]
    tests[[method]] <- colMeans(x[late, ]) - colMeans(x[early, ])
  }
  bind_rows(lapply(tests, function(value)
    data.frame(track = ac$track, value = value, row.names = NULL)), .id = "method")
}
libraries <- bind_rows(lapply(sets, sensitivity), .id = "subset")
print(table(libraries$subset, libraries$method))

# 4. Use the same biological libraries and batch terms as in 41g.
header <- filter(libraries, track == ac$track[1]) %>% select(subset, method)
stopifnot(identical(libraries$track, rep(ac$track, nrow(header))))
values <- matrix(libraries$value, nrow = nrow(ac), dimnames = list(ac$track,NULL))
fits <- track_effects(values, ac) %>% mutate(stage = if_else(age == "adult_minus_P12","interaction",age)) %>%
  select(-mark,-age)
effects <- bind_cols(header[rep(seq_len(nrow(header)),3), ], fits)
print(filter(effects, subset == "AC") %>% select(method,stage,delta,lo,hi,p_perm))
write_precise(libraries, file.path(tables,"ac_sensitivity_libraries.tsv"))
write_precise(effects, file.path(tables,"ac_sensitivity.tsv"))
cat("Saved signal control estimates and transforms in", tables, "\n")
