# 41_development/section_41h_spatial_dna.R
# Is the center-to-flank shift in lab DNA stronger at late than at early sites?
# Unit: the average across a fixed set of loci in one evoC pool, in percentage points.
# Inputs: 01a pool labels, 41f regional fractions and 41g early and late site indices.
# Outputs: 41_development/tables/{frank,zic}_CG{,_libraries}.tsv.gz and
# per-site CpG support in each panel's dna_support.rds.
# Working directory: research/R
# Rscript 41_development/section_41h_spatial_dna.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "41_development/tables"
pools <- dna_pools()
marks <- c("mc","hmc","sum")
regions <- c("core","near","local","regional")
data.table::setDTthreads(2L)
read_dna <- function(panel, window) {
  x <- readRDS(file.path(tables, panel, paste0(window,".rds")))
  stopifnot(all(x$index_anchor == seq_len(nrow(x)) - 1L))
  list(n = x$ncg, percent = dna_percent(x, pools))
}

# 1. A flank starts 501 bp from the center. Remove both the sites and
# the corresponding summed values of the inner window. This early analysis
# worked from the saved fractional means. Chapter 42 uses integer thousandths.
flank_percent <- function(local, near) {
  n <- local$n - near$n
  stopifnot(all(n >= 0))
  total <- function(percentage, count) {
    percentage[count == 0, ] <- 0
    percentage * count
  }
  Map(function(x,y) (total(x, local$n) - total(y, near$n)) / ifelse(n > 0, n, NA_real_),
      local$percent, near$percent)
}
core <- read_dna("frank","core")
near <- read_dna("frank","near")
local <- read_dna("frank","local")
flank <- flank_percent(local, near)
ac <- readRDS(file.path(tables,"frank/sets.rds"))$AC
support <- data.frame(n_core = core$n, n_flank = local$n - near$n)
support$paired <- support$n_core > 0 & support$n_flank > 0
print(table(support$paired[ac$late]))
late <- ac$late[support$paired[ac$late]]
early <- ac$early[support$paired[ac$early]]
spatial <- core$percent$hmc - flank$hmc
late_minus_early <- colMeans(spatial[late, ]) - colMeans(spatial[early, ])
print(data.frame(pools, difference_pp = late_minus_early, row.names = NULL))
print(pool_effects(as.matrix(late_minus_early), pools))

# 2. Keep windows with independent coverage as diagnostics. The two matched
# means and their difference always use exactly the same genomic sites.
mask_sites <- function(percent, good) {
  lapply(percent, function(x) { x[!good, ] <- NA_real_; x })
}
region_profiles <- function(panel) {
  x <- setNames(lapply(regions, function(w) read_dna(panel, w)), regions)
  core <- x$core$percent
  flank <- flank_percent(x$local, x$near)
  support <- data.frame(index_anchor = seq_along(x$core$n) - 1L, n_core = x$core$n,
                        n_flank = x$local$n - x$near$n, n_near = x$near$n,
                        n_local = x$local$n, n_regional = x$regional$n)
  support$paired <- support$n_core > 0 & support$n_flank > 0
  saveRDS(support, file.path(tables,panel,"dna_support.rds"))
  c(lapply(x, "[[", "percent"), list(flank = flank,
    flank_matched = mask_sites(flank, support$paired), core_matched = mask_sites(core, support$paired),
    core_minus_flank = Map("-", core, flank)))
}

# 3. Each locus contributes once, even when the number of CpGs varies.
# All libraries and both marks must be defined at every contributing site.
profile_groups <- function(panel, region, matrices, sets) {
  usable <- Reduce("&", lapply(matrices, function(x) rowSums(!is.finite(x)) == 0))
  window <- if (region %in% regions) region else "local"
  pair_means <- function(pair) {
    by_class <- function(rows) {
      used <- rows[usable[rows]]
      stopifnot(length(used) > 0)
      v <- lapply(matrices, function(x) colMeans(x[used, , drop = FALSE]))
      data.frame(panel, window, n_early = length(pair$early), n_late = length(pair$late),
                 region, mark = rep(marks, each = nrow(pools)), n = length(used),
                 sample = pools$sample_id, value = unlist(v, use.names = FALSE))
    }
    bind_rows(lapply(pair, by_class), .id = "class")
  }
  bind_rows(lapply(sets, pair_means), .id = "subset")
}

# 4. Subtract class means within each pool before fitting a genotype effect.
# The sign of the interaction is adult minus P12. Blocks are sex by batch.
for (panel in c("frank","zic")) {
  sets <- readRDS(file.path(tables,panel,"sets.rds"))
  profiles <- region_profiles(panel)
  libraries <- bind_rows(lapply(names(profiles), function(region)
    profile_groups(panel, region, profiles[[region]], sets)))
  keys <- c("panel","subset","window","n_early","n_late","region","mark","sample")
  first <- filter(libraries, class == "early")
  last <- filter(libraries, class == "late")
  stopifnot(identical(first[keys], last[keys]))
  difference <- mutate(last, class = "late_minus_early", n = NA_integer_, value = value - first$value)
  stacked <- bind_rows(first, last, difference)
  stacked$n_early_supported <- rep(first$n, 3)
  stacked$n_late_supported <- rep(last$n, 3)
  header <- stacked %>% filter(sample == pools$sample_id[1]) %>% select(-sample, -value)
  stopifnot(identical(stacked$sample, rep(pools$sample_id, nrow(header))))
  values <- matrix(stacked$value, nrow = nrow(pools), dimnames = list(pools$sample_id, NULL))
  fitted <- pool_effects(values, pools) %>% mutate(stage = if_else(age == "adult_minus_P12", "interaction", age)) %>%
    select(-age)
  effects <- bind_cols(header[rep(seq_len(nrow(header)), 3), ], fitted)
  print(effects %>% filter(subset %in% c("AC","Zic"), region == "core_minus_flank",
                           mark == "hmc", stage == "adult") %>% select(subset,class,n,delta,lo,hi))
  write_precise(libraries, file.path(tables,paste0(panel,"_CG_libraries.tsv.gz")))
  write_precise(effects, file.path(tables,paste0(panel,"_CG.tsv.gz")))
}
cat("Saved percentage-point comparisons in", tables, "\n")
