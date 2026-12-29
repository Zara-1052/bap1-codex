# 41_development/section_41l_rounding.R
# Can the floating subtraction issue in 40a explain the external-site result?
# Unit: a matched set of sites measured in each pool.
# Inputs: 41f windows, 41g sets, 41h floating contrasts, 01a pool labels.
# Outputs: 41_development/tables/{frank,zic}/paired_dna.rds,
# integer_contrasts.tsv.gz, rounding_changes.tsv.gz.
# Working directory: research/R
# Rscript 41_development/section_41l_rounding.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/spatial_totals.R")
source("shared/precision.R")
tables <- "41_development/tables"
pools <- dna_pools()
data.table::setDTthreads(2L)
region_names <- c(core_matched = "core", flank_matched = "flank", core_minus_flank = "core_minus_flank")

# 1. The early analysis subtracted sums reconstructed from two floating
# means. Return to exact integer thousandths before subtracting in each
# window. Compare the same sites, keeping weights and model fixed.
paired_profiles <- function(panel) {
  folder <- file.path(tables,panel)
  sets <- readRDS(file.path(folder, "sets.rds"))
  dna <- paired_dna(folder,pools)
  saveRDS(dna,file.path(folder,"paired_dna.rds"))
  support <- readRDS(file.path(folder,"dna_support.rds"))
  stopifnot(identical(dna$paired,support$paired))
  rows <- list()
  for (region in names(region_names)) {
    profiles <- dna[[region_names[[region]]]]
    for (mark in names(profiles)) {
      values <- profiles[[mark]]
      for (name in names(sets)) {
        early <- sets[[name]]$early
        late <- sets[[name]]$late
        a <- colMeans(values[early[dna$paired[early]], ])
        b <- colMeans(values[late[dna$paired[late]], ])
        rows[[length(rows)+1L]] <- data.frame(panel,subset = name,region,mark,
          class = rep(c("early","late","late_minus_early"),each = nrow(pools)),
          sample = pools$sample_id, value = c(a,b,b-a))
      }
    }
  }
  bind_rows(rows)
}
panels <- c("frank","zic")
measurements <- bind_rows(lapply(panels, paired_profiles))
header <- measurements %>% filter(sample == pools$sample_id[1]) %>% select(-sample,-value)
stopifnot(identical(measurements$sample,rep(pools$sample_id,nrow(header))))
values <- matrix(measurements$value,nrow = nrow(pools),dimnames = list(pools$sample_id,NULL))
fits <- pool_effects(values,pools) %>% mutate(stage = if_else(age=="adult_minus_P12","interaction",age)) %>%
  select(-age)
integer_effects <- bind_cols(header[rep(seq_len(nrow(header)),3), ],fits)
write_precise(integer_effects,file.path(tables,"integer_contrasts.tsv.gz"))

# 2. Track estimates, uncertainty, signs and threshold crossings separately.
floating <- bind_rows(lapply(panels,function(panel)
  data.table::fread(file.path(tables,paste0(panel,"_CG.tsv.gz")),data.table = FALSE, na.strings = "NA"))) %>%
  filter(region %in% names(region_names))
keys <- c("panel","subset","region","mark","class","stage")
fields <- c(keys,"delta","se","lo","hi","p","p_perm")
changes <- inner_join(select(floating,all_of(fields)), select(integer_effects,all_of(fields)),
                      by = keys, suffix = c("_floating","_integer"), relationship = "one-to-one") %>%
  mutate(change = delta_integer - delta_floating,
         direction_change = sign(delta_integer) != sign(delta_floating),
         interval_change = (lo_integer * hi_integer <= 0) != (lo_floating * hi_floating <= 0),
         permutation_change = p_perm_integer != p_perm_floating)
stopifnot(nrow(changes) == nrow(floating),nrow(changes) == nrow(integer_effects))
print(changes %>% group_by(panel) %>% summarise(comparisons = n(), largest = max(abs(change)),
      largest_se = max(abs(se_integer - se_floating)), signs = sum(direction_change),
      intervals = sum(interval_change), permutations = sum(permutation_change,na.rm=TRUE)))
write_precise(changes,file.path(tables,"rounding_changes.tsv.gz"))
cat("Integer sensitivity and matched sites in", tables, "\n")
