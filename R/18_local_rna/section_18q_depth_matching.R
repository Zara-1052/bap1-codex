# 18_local_rna/section_18q_depth_matching.R
# How much of repeated RNA detection could be explained by unequal depth?
# Unit    A site by adult library count, thinned at the library-specific retention probability
# Inputs  18e summit counts and normalization, 18j tile counts and context
# Outputs 18_local_rna/tables/*depth_match*, depth_draws.tsv.gz, depth_checksums.tsv and illustrative_zero_count_power.tsv
# From research/R in mariner_env run   Rscript 18_local_rna/section_18q_depth_matching.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/summit_groups.R")
source("18_local_rna/tile_groups.R")
out <- "18_local_rna/tables"
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
sites <- readRDS(file.path(out,"summit_sites.rds"))
summit <- readRDS(file.path(out,"summit_rna.rds"))$total_core
x <- tile_panel(out)
tile <- readRDS(file.path(out,"tile_rna.rds"))$frag
seed <- 2218L
draws <- 50L
np <- reticulate::import("numpy",convert = FALSE)
rng <- np$random$default_rng(seed)

# 18q.1  Equalize unique autosomal fragment depth in expectation
# Every site in a library has the same retention fraction. This simulates
# marginal detection. One fragment can contribute to more than one site.
stopifnot(identical(colnames(summit),meta$public_name),identical(colnames(tile),meta$public_name),
          identical(meta$condition,rep(c("ctrl","mut"),7)))
sample <- meta %>% select(public_name,condition,size_factor,unique_factor) %>%
  mutate(thinning_fraction = min(unique_factor)/unique_factor)
print(sample)
readr::write_tsv(sample,file.path(out,"depth_match_samples.tsv"),num_threads = 1)

# 18q.2  Fix the groups before drawing any RNA counts
g <- summit_groups(readRDS(file.path(out,"membership.rds")),sites) %>% filter(early == 1,late == 1)
summit_sets <- list()
for (group in c("R_below","R_gain")) {
  d <- g[g$group == group, ]
  for (subset in c("all","distal","distal_intergenic_2kb")) {
    include <- summit_subsets(d)[[subset]]
    summit_sets[[paste0(group,"_",subset)]] <- d$index[include]
  }
}
tile_sets <- list()
masks <- list(all = rep(TRUE,nrow(x)),distal_outside = x$distal & !x$ring_tested,
              distal_outside_intergenic_2kb = x$distal & !x$ring_tested & x$all_body > 2000)
for (direction in c("gain","loss")) {
  for (flag in c("both","k4_alone","ring_alone","neither")) {
    for (subset in names(masks)) {
      include <- x[[paste0(direction,"11")]] & x[[paste0("flag_",flag)]] & masks[[subset]]
      tile_sets[[paste0(direction,"11_",flag,"_",subset)]] <- which(include)
    }
  }
}

# 18q.3  Count each form of support in the original and thinned libraries
detection <- function(n) {
  ctrl <- n[,ctrl_col]
  mut <- n[,mut_col]
  csum <- rowSums(ctrl)
  msum <- rowSums(mut)
  c5 <- csum >= 5 & rowSums(ctrl > 0) >= 3
  m5 <- msum >= 5 & rowSums(mut > 0) >= 3
  cbind(ctrl_any = csum > 0,mut_any = msum > 0,ctrl_5in3 = c5,mut_5in3 = m5,
        zero_both = csum == 0 & msum == 0,mut_repeat_only = csum == 0 & m5,ctrl_repeat_only = msum == 0 & c5)
}
thin <- function(counts,groups,population) {
  n <- np$ascontiguousarray(counts,dtype = "int64")
  p <- sample$thinning_fraction
  totals <- function(n) {
    detected <- detection(n)
    vapply(groups,function(idx) colSums(detected[idx, ,drop = FALSE]),numeric(ncol(detected)))
  }
  raw <- totals(counts)
  results <- hashes <- list()
  for (i in seq_len(draws)) {
    # The original PCG64 stream provides independent binomial draws in
    # site-by-library order. Preserve the exact drawn matrix identity.
    observation <- array_from_file(rng$binomial(n,p))
    stopifnot(all(observation <= counts),all(observation >= 0))
    trial <- totals(observation)
    results[[i]] <- data.frame(population,draw = i,group = rep(names(groups),each = nrow(raw)),
      n = rep(lengths(groups),each = nrow(raw)),metric = rep(rownames(raw),length(groups)),
      raw = as.vector(raw),selected = as.vector(trial),row.names = NULL)
    bytes <- writeBin(as.integer(observation),raw(),size = 4L,endian = "little")
    hashes[[i]] <- data.frame(population,draw = i,cells = length(observation),count = sum(observation),
                              sha256 = digest::digest(bytes,algo = "sha256",serialize = FALSE))
  }
  all <- bind_rows(results)
  summary <- all %>% group_by(group,n,metric,raw) %>%
    summarise(draw_mean = mean(selected),draw_q025 = quantile(selected,.025),draw_q975 = quantile(selected,.975),
              draws = dplyr::n(),.groups = "drop")
  list(summary = summary,results = all,hashes = bind_rows(hashes))
}
# Continue the same stream from summits to tiles.
a <- thin(summit,summit_sets,"summit")
b <- thin(tile,tile_sets,"tile")
print(filter(a$summary,group == "R_gain_distal",metric %in% c("ctrl_5in3","mut_5in3")))
print(filter(b$summary,group == "gain11_both_distal_outside",metric %in% c("ctrl_5in3","mut_5in3")))
readr::write_tsv(a$summary,file.path(out,"summit_depth_match.tsv"),num_threads = 1)
readr::write_tsv(b$summary,file.path(out,"tile_depth_match.tsv"),num_threads = 1)
readr::write_tsv(bind_rows(a$results,b$results),file.path(out,"depth_draws.tsv.gz"),num_threads = 1)
readr::write_tsv(bind_rows(a$hashes,b$hashes),file.path(out,"depth_checksums.tsv"),num_threads = 1)

# 18q.4  A zero count need not imply no underlying RNA
# Under a homogeneous Poisson model, P(no fragments) = exp(−rate × exposure).
# The illustrative upper bound is per unit size-factor library, conditional
# on these exposures. It cannot constrain initiation of unstable transcripts.
power <- meta %>% group_by(condition) %>% summarise(total_size_factor = sum(size_factor),.groups = "drop") %>%
  mutate(zero_read_poisson_upper95 = -log(.05)/total_size_factor)
for (rate in c(.1,.25,.5,1)) power[[paste0("pzero_rate_",rate)]] <- exp(-power$total_size_factor*rate)
print(power)
readr::write_tsv(power,file.path(out,"illustrative_zero_count_power.tsv"),num_threads = 1)
cat("Saved",draws,"thinning trials per population and sampling calculations to",out,"\n")
