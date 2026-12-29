# 93_rechecks/section_93f1_library_overlap.R
# Were genomic groups and measurements independent at the library and mouse levels?
# Unit    A recorded library, its donor when known, or a nominated 500 bp tile
# Inputs  02 K36 donors, 19p RNA roles, 21a splits, 25 and 29 BAMs, 45–46 profiles and 93b2 contrasts
# Outputs 93_rechecks/tables/roles/ with the donor links, split memberships and RING1B classifications
# From research/R run   Rscript 93_rechecks/section_93f1_library_overlap.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "93_rechecks/tables/roles"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
donors <- read.delim("02_chromatin_signals/tables/k36_to_pools.tsv")
pools <- read.delim("93_rechecks/tables/four/pools.tsv")
pair_effects <- read.delim("93_rechecks/tables/four/contrasts_by_pool.tsv.gz")
rna <- read.delim("19_long_genes/four_group/library_scores.tsv")
splits <- read.delim("21_variant/tables/splits.tsv")
roster <- read.delim("25_ring1b/tables/libraries.tsv")
bam <- read.delim("29_polycomb/tables/bam/bam_verified.tsv")
inputs <- read.delim("46_ring_dna/tables/fragment_counts.tsv")
tiles <- readRDS("45_acquisition/tables/windows.rds")

# 93f1.1  Follow the actual training and test pools
# Balancing uses two controls at each age. Testing uses the other
# suffix or batch. Each DNA pool serves both roles across assignments.
evaluations <- pair_effects %>%
  filter(drop == "full", scheme == "dna", scope == "recounted", form == "H") %>%
  inner_join(select(pools, pair, sample_id_control, sample_id_mutant),
             by = "pair", relationship = "one-to-one")
training <- pools %>% transmute(train = fold, training_age = stage, training_control = sample_id_control)
comparisons <- inner_join(evaluations, training, by = "train", relationship = "many-to-many") %>%
  mutate(reused = training_control == sample_id_control | training_control == sample_id_mutant)
stopifnot(!any(comparisons$reused), nrow(comparisons) == 4 * nrow(pools))
print(head(comparisons[c("pair", "train", "training_control", "sample_id_control", "sample_id_mutant")]))
write_precise(comparisons, file.path(out, "DNA_pairs.tsv"))

# 93f1.2  A shared donor can have two distinct assay libraries
# Match the K36me2 preparation records to both measured DNA outcomes.
# The batch-2 pools share animals with this chromatin comparison. Their
# library identifiers must remain distinct from the histone preparation.
paired_DNA <- bind_rows(
  transmute(evaluations, pair, pool = sample_id_control, condition = "ctrl"),
  transmute(evaluations, pair, pool = sample_id_mutant, condition = "mut"))
k36 <- filter(donors, mark == "k36me2")
linked <- paired_DNA %>% left_join(k36, by = c("pool" = "sample", "condition"),
                                  relationship = "one-to-many")
not_assigned <- anti_join(k36, paired_DNA, by = c("sample" = "pool", "condition"))
stopifnot(!nrow(not_assigned), !anyDuplicated(k36$tag))
print(linked %>% count(pool, condition, wt = !is.na(tag), name = "shared_mice"))
write_precise(linked, file.path(out, "histone_to_DNA.tsv"))

# 93f1.3  Check each library's role within its own comparison
# Pair 4 supplied a baseline control in the RNA analysis. Reserve pairs
# 3, 5, 6 and 7 to estimate the adult effect. The pooled adult fit uses all.
rna_roles <- rna %>% transmute(accession, public_name, stage, condition, number,
                              training_control, held, all_adult = stage == "adult")
stopifnot(!anyDuplicated(rna_roles$accession), !any(rna_roles$training_control & rna_roles$held))
print(count(rna_roles, stage, condition, training_control, held))
# Assignments A and B use distinct tracks. This does not imply that
# different chromatin assays used different animals.
chromatin <- splits %>% group_by(mark, condition) %>%
  summarise(A = sum(split == "A"), B = sum(split == "B"),
            shared = length(intersect(track[split == "A"], track[split == "B"])), .groups = "drop")
stopifnot(!anyDuplicated(splits$track), !any(chromatin$shared))
print(chromatin)
write_precise(rna_roles, file.path(out, "RNA_roles.tsv"))
write_precise(chromatin, file.path(out, "chromatin_split.tsv"))

# 93f1.4  Which RING1B collection defines the gain flags?
# Match the actual fragment library names to their BAM records, then
# reconstruct the thresholds in the tail panel. The earlier preparation
# supplies a separate recurrence sensitivity in chapter 45.
ring <- inputs %>% filter(mark %in% c("ring", "ring_extra"), included) %>%
  select(sample, mark, collection, gt, unique) %>%
  left_join(select(roster, sample, cond, pair, prep, primary, index, bamReads),
            by = "sample", relationship = "one-to-one") %>%
  left_join(select(bam, sample, bam, role), by = "sample", relationship = "one-to-one")
stopifnot(!anyNA(ring), all(ring$gt == ring$cond), all(ring$bamReads == ring$bam),
          all(ring$primary == (ring$mark == "ring")))
print(select(ring, sample, collection, gt, index, prep, primary))
flags <- tiles %>% transmute(chrom, start, gain11, distal, ring_tested, ring_pool, ring_d,
    k4 = k4_pool >= 10 & k4_d > 0.5, ring = ring_pool >= 10 & ring_d > 0.5,
    both = k4 & ring, no_Ac_loss = !(ac_pool >= 10 & ac_d < -0.5),
    gain_KR = gain11 & both & no_Ac_loss, distal_dual = gain11 & distal & !ring_tested & both)
print(count(flags, gain11, ring, both))
cat(sum(flags$gain_KR), "gain windows with KR and no Ac loss,",
    sum(flags$distal_dual), "distal dual-mark gains outside RING1B peak tests\n")
write_precise(ring, file.path(out, "RING1B_libraries.tsv"))
write_precise(flags, file.path(out, "RING1B_windows.tsv.gz"))
cat("Saved the donor and library checks in", out, "\n")
