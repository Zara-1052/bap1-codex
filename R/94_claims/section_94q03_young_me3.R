# 94_claims/section_94q03_young_me3.R
# Did every bound class lose H3K27me3 share at P12?
# Unit    A library and a 50 bp chromatin class, compared in numbered pairs
# Inputs  22a genomic territory, 25d unique midpoint counts, 92o workbook-start recount
# Outputs 94_claims/tables/me3/ with counts, share changes, weak-IP predictions and alternatives
# From research/R run   Rscript 94_claims/section_94q03_young_me3.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/me3"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
territory <- read.delim("22_ubiquitin/tables/territory.tsv")
original <- as.data.frame(readRDS("25_assays/tables/all_counts.rds"))
updated <- as.data.frame(readRDS("92_provenance/tables/overlay/assays/all_counts.rds"))
readable <- c("quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only")
bound <- c("ub_other", "active", "bivalent", "me3_only")

# 94q03.1  Follow the first P12 control and its mutant partner
# One unique template contributes to one of the seven readable classes
# or to the separate unreadable group. The superimposed DiffBind labels
# are overlapping measurements and do not enlarge the denominator.
early <- filter(original, assay == "H3K27me3_P12", version == "full")
first_pair <- filter(early, pair == early$pair[1])
first_pair$denominator <- rowSums(first_pair[readable])
first_pair$bound_count <- rowSums(first_pair[bound])
first_pair$bound_share <- first_pair$bound_count / first_pair$denominator
first_pair$active_share <- first_pair$active / first_pair$denominator
print(select(first_pair, library, genotype, denominator, bound_count, bound_share, active, active_share))
print(with(first_pair, log2(bound_share[genotype == "mut"] / bound_share[genotype == "ctrl"])))
print(with(first_pair, log2(active_share[genotype == "mut"] / active_share[genotype == "ctrl"])))

# 94q03.2  Change one denominator or overlay convention at a time
# The review used readable unique fragments. Its description also mentioned
# n_q30, which includes duplicates and unreadable bases. Keep that denominator
# alone as a diagnostic and separately match numerator and denominator rules.
library_shares <- function(counts, policy) {
  duplicates <- policy == "all_q30_with_duplicates"
  prefix <- if (duplicates) "dup_" else ""
  core <- counts[paste0(prefix, readable)]
  names(core) <- readable
  depth <- switch(policy,
    readable_unique = rowSums(core),
    all_unique = counts$n_unique,
    q30_denominator_only = counts$n_mapq30,
    all_q30_with_duplicates = counts$n_mapq30)
  stopifnot(all(depth > 0), all(rowSums(core) + counts[[paste0(prefix, "unreadable")]] ==
       if (duplicates) counts$n_mapq30 else counts$n_unique))
  shares <- as.data.frame(as.matrix(core) / depth)
  shares$quiet <- shares$quiet_inter + shares$quiet_genic
  shares$bound_all4 <- rowSums(shares[bound])
  shares$me3_bound <- shares$bivalent + shares$me3_only
  # ov_ is the historical overlay numerator. rd_ removes unreadable bins.
  for (call in c("ov_up", "ov_down", "rd_up", "rd_down"))
    shares[[call]] <- counts[[paste0(prefix, call)]] / depth
  cbind(counts[c("start_rule", "library", "assay", "stage", "date", "pair", "genotype")],
        policy, depth, shares)
}
counts <- bind_rows(as_read = original, workbook = updated, .id = "start_rule") %>%
  filter(assay %in% c("H3K27me3_P12", "H3K27me3_adult"), version == "full", assay_sample)
stopifnot(!anyDuplicated(counts[c("library", "start_rule")]))
write_precise(select(counts, start_rule, library, assay, stage, date, pair, genotype,
  n_raw, n_mapq30, n_unique, all_of(readable), unreadable, ov_up, ov_down, rd_up, rd_down),
  file.path(out, "counts.tsv"))
policies <- c("readable_unique", "all_unique", "q30_denominator_only", "all_q30_with_duplicates")
shares <- bind_rows(lapply(policies, function(policy) library_shares(counts, policy)))
write_precise(shares, file.path(out, "library_shares.tsv"))

# 94q03.3  Take the mutant-to-control log ratio inside each pair
# Restricting the denominator can move all effects in one library together.
# Test whether the direction for any one class changes as a result.
fields <- c(readable, "quiet", "bound_all4", "me3_bound", "ov_up", "ov_down", "rd_up", "rd_down")
effects <- shares %>% group_by(start_rule, policy, stage, date, pair) %>%
  summarise(across(all_of(fields), ~ log2(.x[genotype == "mut"] / .x[genotype == "ctrl"])),
            .groups = "drop")
print(filter(effects, start_rule == "as_read", policy == "readable_unique", stage == "P12") %>%
        select(pair, quiet, active, ub_other, bivalent, me3_only, bound_all4))
write_precise(effects, file.path(out, "pair_changes.tsv"))
summaries <- effects %>% group_by(start_rule, policy, stage) %>%
  summarise(across(all_of(fields), mean), .groups = "drop")
write_precise(summaries, file.path(out, "pair_means.tsv"))
changes <- effects %>% select(start_rule, policy, stage, pair, all_of(fields)) %>%
  tidyr::pivot_longer(cols = all_of(fields), names_to = "class", values_to = "effect") %>%
  group_by(pair, class) %>%
  mutate(reference = effect[start_rule == "as_read" & policy == "readable_unique"],
         difference = effect - reference, sign_changed = sign(effect) != sign(reference)) %>% ungroup()
print(changes %>% group_by(policy, start_rule) %>% summarise(switched = sum(sign_changed), .groups = "drop"))
write_precise(changes, file.path(out, "alternative_denominators.tsv"))

# 94q03.4  Would uniform dilution predict the signs?
# With uniform background over readable territory, lower specific yield
# moves an enriched class toward its territory fraction. An enriched class
# whose share rises contradicts this simple, one-parameter account.
base <- territory %>% filter(cls %in% readable) %>% group_by(cls) %>%
  summarise(bp = sum(bp), .groups = "drop") %>% mutate(fraction = bp / sum(bp))
quiet <- filter(base, cls %in% c("quiet_inter", "quiet_genic"))
base <- bind_rows(base, data.frame(cls = "quiet", bp = sum(quiet$bp), fraction = sum(quiet$fraction)))
labels <- c("quiet", "flank", bound)
baseline <- shares %>% filter(stage == "P12", start_rule == "as_read", policy == "readable_unique",
                              genotype == "ctrl") %>% select(pair, all_of(labels)) %>%
  tidyr::pivot_longer(-pair, names_to = "class", values_to = "control")
enrichment <- changes %>% filter(stage == "P12", start_rule == "as_read", policy == "readable_unique",
                                  class %in% labels) %>%
  select(pair, class, effect) %>% left_join(baseline, by = c("pair", "class"), relationship = "one-to-one") %>%
  left_join(base, by = c("class" = "cls"), relationship = "many-to-one") %>%
  mutate(enrichment = control / fraction, dilution_sign = sign(1 - enrichment),
         consistent_sign = dilution_sign == sign(effect))
print(filter(enrichment, class %in% c("active", "ub_other")) %>%
        select(pair, class, enrichment, effect, consistent_sign))
write_precise(base, file.path(out, "territory.tsv"))
write_precise(enrichment, file.path(out, "control_enrichment.tsv"))
cat("Saved class and pair comparisons in", out, "\n")
