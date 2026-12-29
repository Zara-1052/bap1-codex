# 96_matched_centers/section_96mc01_center_contrasts.R
# Do centers with similar relative H2AK119ub gains show the same DNA response?
# Unit: a weighted comparison of one mutant and one control tissue pool,
# with eight choices of discovery pools and test sex within each group.
# Inputs: 81h matched DNA assignments and 85b fixed chromatin summaries.
# Outputs: tables/levels.tsv, center_changes.tsv, individual_pairs.tsv,
# chromatin_by_group.tsv and center_and_flank.tsv.
# Working directory: research/R
# Rscript 96_matched_centers/section_96mc01_center_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "96_matched_centers/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dna <- read.delim("81_joint_sites/tables/matched_assignments.tsv.gz")
marks <- read.delim("85_window_prediction/tables/context_frozen.tsv")
assignment_key <- read.delim("79_same_sites/regions/assignments.tsv")
bands <- c("core","mid","outer")
labels <- c(KR = "H3K4me3 and RING1B gain", Ac = "H3K27ac loss")

# 1. Use the adult positive read match, retaining only positions eligible
# at all three bands. Track the actual names of the held-out adult pools.
used <- dna %>% filter(comparison == "raw_U", mask == "windows", zone %in% bands) %>%
    left_join(select(assignment_key, assignment = column, adult_control, adult_mutant),
              by = "assignment", relationship = "many-to-one") %>%
    mutate(pair = paste0(if_else(grepl("-F", adult_control), "F", "M"),
                         if_else(endsWith(adult_control,"-B2"), "2", "1")))
if (anyNA(used$adult_control) || anyDuplicated(used[c("group","zone","assignment")])) {
    print(head(used)); stop("Check the assignment key")
}
stopifnot(all(table(used$zone,used$group,used$pair)==2L),
          all(used$group %in% names(labels)), min(used$mass)>0)
core <- filter(used, zone == "core")
print(core %>% filter(pair == "F1") %>%
    select(assignment, group, adult_control, adult_mutant, n, mass, adult_T_c, adult_T_m))

# 2. Split the classified bars into M and H. Total modification T also
# includes calls that the assay could not assign to a chemical form.
levels <- core %>% select(group,assignment,matches("^(P12|adult)_[MHT]_[cm]$")) %>%
    tidyr::pivot_longer(matches("^(P12|adult)_[MHT]_[cm]$"),
        names_to = c("stage", "mark", "code"), names_pattern = "(.+)_(.)_(.)",
        values_to = "value") %>%
    group_by(group,stage,code,mark) %>% summarise(pct = mean(value), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = mark, values_from = pct) %>%
    mutate(condition = if_else(code == "c", "control", "mutant"),
           typed = M + H, untyped = T - typed)
stopifnot(all(levels$untyped >= 0), nrow(levels) == 8L)
print(levels)
write_precise(levels, file.path(out, "levels.tsv"))

# 3. Estimate mutant minus control separately for each chemical form.
# The CAC measurement comes from combined EM tracks. It has no matched
# per-pool variance here. Its columns change with the selected regions.
changes <- core %>% group_by(group) %>% summarise(
    M = mean(adult_M_m - adult_M_c), H = mean(adult_H_m - adult_H_c),
    T = mean(adult_T_m - adult_T_c), CAC = mean(CAC_m - CAC_c), .groups = "drop") %>%
    mutate(untyped = T - (M+H))
print(changes)
write_precise(changes, file.path(out,"center_changes.tsv"))

# 4. Compare 500 bp cores and their 1–2 kb and 3–12.5 kb flanks.
# Each adult comparison appears under two early discovery choices.
# Pool uncertainty uses four observations, not eight.
individual <- used %>% group_by(group, zone, pair, adult_control, adult_mutant) %>%
    summarise(effect = mean(adult_T_m - adult_T_c), .groups = "drop")
profile <- individual %>% group_by(group,zone) %>%
    summarise(estimate = mean(effect), pairs = n(), se = sd(effect)/sqrt(pairs), .groups = "drop") %>%
    mutate(pool_lo = estimate - qt(.975, pairs-1)*se, pool_hi = estimate + qt(.975, pairs-1)*se)
print(profile)
write_precise(individual, file.path(out,"individual_pairs.tsv"))
write_precise(profile, file.path(out,"center_and_flank.tsv"))

# 5. Two nearby ubiquitin numbers describe different quantities. Ub_size
# is the selection statistic. The presentation labels use the central
# kilobase profile from 85b, as do the other adult chromatin changes.
chromatin <- marks %>% filter(comparison == "raw_U",
    grepl("^center1k_",field) | field %in% c("Ub_size","nref","oe")) %>%
    group_by(group,field) %>%
    summarise(assignments = n_distinct(assignment), value = mean(value), .groups = "drop")
stopifnot(all(chromatin$assignments == 8L), !anyNA(chromatin$value))
print(filter(chromatin, field %in% c("Ub_size","center1k_adult_ub_D","center1k_adult_ac_D")))
write_precise(chromatin,file.path(out, "chromatin_by_group.tsv"))
cat("Saved all developmental groups, pool changes and mark means in", out, "\n")
