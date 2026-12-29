# 93_rechecks/section_93c1_nominated_blocks.R
# Does a single failed high or low block exclude the whole gene?
# Unit    One gene and a high-low pair of interior blocks per chromatin assignment
# Inputs  29c17 orientation pairs, 48e DNA per block, 45a pool identities
# Outputs 93_rechecks/tables/inside/ with eligibility, pool contrasts and assignment weights
# From research/R run   Rscript 93_rechecks/section_93c1_nominated_blocks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("93_rechecks/pool_comparisons.R")
nominations <- read.delim("29_coding/tables/within_orientation_initial_pairs.tsv.gz")
blocks <- readRDS("48_inside_genes/connected/dna.rds")
pools <- pool_pairs(read.delim("45_acquisition/tables/libraries.tsv"))
out <- "93_rechecks/tables/inside"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
example_gene <- "Xkr4"
minimum <- 20L
stopifnot(all(nominations$mode == "map30", nominations$area == "internal",
              nominations$driver == "k36", nominations$match == "sequence",
              nominations$baseline == "none"), !anyDuplicated(nominations[c("id", "split")]),
          !anyDuplicated(blocks[c("id", "block")]), !anyDuplicated(blocks[c("id", "ordinal")]))
print(distinct(nominations, split, selected, control, checked) %>% head())

# 93c1.1  Which block identifier connects the two files?
# An ordinal starts again in every gene. Test both readings of "high"
# against the requirement that selected blocks lie inside the gene.
identities <- nominations %>% select(id, split, high, low) %>%
  left_join(transmute(blocks, id, high = ordinal, as_ordinal = internal), by = c("id", "high"),
            relationship = "many-to-one") %>%
  left_join(transmute(blocks, id, high = block, as_block = internal), by = c("id", "high"),
            relationship = "many-to-one")
key_match <- bind_rows(lapply(c("as_ordinal", "as_block"), function(field) {
  candidate <- identities[[field]]
  data.frame(key = field, nominations = length(candidate), missing = sum(is.na(candidate)),
             internal = sum(candidate, na.rm = TRUE), fraction = mean(coalesce(candidate, FALSE)))
}))
print(key_match)
write_precise(key_match, file.path(out, "key_match.tsv"))
write_precise(identities, file.path(out, "key_lookup.tsv.gz"))

# 93c1.2  Exclude an entire gene when any nominated block fails
# A block may serve on either side in different assignments. Distinguish
# insufficient support, flagged bases and failures elsewhere in the gene.
needed <- bind_rows(transmute(nominations, id, split, side = "high", block = high),
                    transmute(nominations, id, split, side = "low", block = low))
eligibility <- needed %>%
  left_join(select(blocks, id, name, chrom, block, internal, n, gap, cre, artifact),
            by = c("id", "block"), relationship = "many-to-one") %>%
  mutate(absent = is.na(n), supported = !absent & n >= minimum, flagged = gap | cre | artifact,
         passed = supported & !flagged) %>%
  group_by(id) %>% mutate(retain = all(passed)) %>% ungroup()
print(count(eligibility, absent, supported, flagged, retain))
if (any(!eligibility$internal & !eligibility$absent)) {
  print(head(filter(eligibility, !internal)))
  stop("A nomination uses an external block")
}
genes <- eligibility %>% group_by(id, name, chrom, retain) %>%
  summarise(blocks = n_distinct(block), any_absent = any(absent), any_flagged = any(flagged),
            minimum_dyads = min(n), .groups = "drop")
stopifnot(!anyDuplicated(genes$id), !anyNA(genes$retain))
tested <- nominations %>% inner_join(genes, by = "id", relationship = "many-to-one")
stopifnot(nrow(tested) == nrow(nominations), all(tested$weight > 0))
by_split <- tested %>% group_by(split) %>%
  summarise(genes = n(), retained = sum(retain), all_mass = sum(weight),
            kept_mass = sum(weight[retain]), fraction = kept_mass / all_mass, .groups = "drop")
cat(sum(genes$retain), "of", nrow(genes), "genes retained. Mean retained fraction",
    mean(by_split$fraction), "\n")
write_precise(eligibility, file.path(out, "decisions.tsv.gz"))
write_precise(genes, file.path(out, "gene_screen.tsv"))
write_precise(by_split, file.path(out, "retained_weights.tsv"))

# 93c1.3  Compare changes in 5hmCG share within one gene
# The share uses typed modified cytosines, 100 H / (M + H), after averaging
# over the CpGs in each block. It is calculated separately in every pool.
eligible_pairs <- tested %>% filter(retain) %>%
  left_join(select(by_split, split, kept_mass), by = "split", relationship = "many-to-one") %>%
  mutate(split_weight = weight / kept_mass, pooled_weight = weight / sum(weight))
used <- distinct(filter(eligibility, retain), id, block) %>%
  left_join(blocks, by = c("id", "block"), relationship = "one-to-one")
for (i in 0:15) {
  h <- used[[paste0("H", i)]]
  m <- used[[paste0("M", i)]]
  if (any(h + m <= 0)) {
    print(used[which(h + m <= 0)[1], c("id", "block")])
    stop("Undefined share at pool ", i)
  }
  used[[paste0("S", i)]] <- 100 * h / (m + h)
}
example <- filter(eligible_pairs, name == example_gene, split == 0)
if (!nrow(example)) example <- eligible_pairs[1, ]
example_blocks <- filter(used, id == example$id, block %in% c(example$high, example$low)) %>%
  transmute(id, block, n, side = if_else(block == example$high, "high", "low"),
            control = S8, mutant = S12, change = S12 - S8)
print(example_blocks)
cat("Female batch 1 high minus low share change",
    with(example_blocks, change[side == "high"] - change[side == "low"]), "points\n")
write_precise(example_blocks, file.path(out, "example.tsv"))

# 93c1.4  Repeat before pooling samples or counting gene directions
# Row indices are safe only after checking the gene and occupied block.
high <- match(eligible_pairs$high, used$block)
low <- match(eligible_pairs$low, used$block)
stopifnot(!anyDuplicated(used$block), used$id[high] == eligible_pairs$id,
          used$id[low] == eligible_pairs$id, all(high != low))
changes <- list()
for (form in c("T", "M", "H", "S")) {
  all_pairs <- as.matrix(used[paste0(form, pools$offset_mutant)]) -
               as.matrix(used[paste0(form, pools$offset_control)])
  colnames(all_pairs) <- pools$pair
  record <- eligible_pairs %>% select(id, name, chrom, split, high, low, weight, split_weight, pooled_weight)
  difference <- all_pairs[high, , drop = FALSE] - all_pairs[low, , drop = FALSE]
  adult <- pools$stage == "adult"
  record$adult_high <- rowMeans(all_pairs[high, adult, drop = FALSE])
  record$adult_low <- rowMeans(all_pairs[low, adult, drop = FALSE])
  changes[[form]] <- cbind(record, difference)
}
by_gene_assignment <- bind_rows(changes, .id = "form")
write_precise(by_gene_assignment, file.path(out, "pool_changes.tsv.gz"))
cat("Saved", nrow(by_gene_assignment), "gene, assignment and DNA form rows in", out, "\n")
