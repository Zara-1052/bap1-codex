# Rscript verification/contacts/check_93f.R
# Exact sample, threshold and text comparisons across the independent checks.
source("verification/contacts/compare.R")
source("shared/formats.R")
v <- "verification/contacts"
review <- "../reviews/opus_audit/astra_unreviewed"
read_new <- function(name) fread(file.path("93_rechecks/tables/roles", name))
checks <- list()
linked <- read_new("histone_to_DNA.tsv")
cohort <- fread("../investigations/cohorts/results/k36_to_pools.tsv")[mark == "k36me2"]
setnames(cohort, "sample", "pool")
checks$donor <- check_columns(linked[!is.na(tag)], cohort, "shared animals", c("tag", "pool"),
  c("condition", "sex", "track", "batch", "submitted_label", "rep"))
stopifnot(linked[!is.na(tag), uniqueN(tag)] == 12, all(linked[!is.na(tag), batch] == 2))
d <- read_new("DNA_pairs.tsv")
p <- fread("../investigations/acquisition/results/libraries.tsv")
train <- p[match(d$training_control, sample_id)]
fold <- train$batch
fold[train$stage == "P12"] <- as.integer(sub(".*-", "", train$sample_id[train$stage == "P12"]))
stopifnot(nrow(d) == 32L, !any(d$reused), all(train$condition == "control"),
          identical(d$train, fold), all(d$train != d$fold))
checks$dna <- check_columns(d[, .(n = .N, distinct_training = uniqueN(training_control)), by = pair],
  data.frame(pair = unique(d$pair), n = 4L, distinct_training = 4L), "DNA assignment", "pair")
rna <- read_new("RNA_roles.tsv")
r <- rna[stage == "adult"]
stopifnot(!any(r$held & r$training_control), nrow(r) == 14L)
checks$rna <- check_columns(r[, .(accession, training_control, held)],
  r[, .(accession, training_control = number %in% c(1,2,4) & condition == "ctrl",
         held = number %in% c(3,5,6,7))], "reserved libraries", "accession")
splits <- fread("../investigations/asymmetry/results/splits.tsv")
checks$split <- check_columns(read_new("chromatin_split.tsv"),
   splits[, .(A = sum(split == "A"), B = sum(split == "B"),
              shared = length(intersect(track[split == "A"], track[split == "B"]))), by = .(mark, condition)],
   "assay splits", c("mark", "condition"))

# Separate the primary three pairs from the earlier sensitivity.
ring <- read_new("RING1B_libraries.tsv")
stopifnot(identical(sort(ring[primary == TRUE, index]), 1:6),
  identical(sort(ring[primary == FALSE, index]), 9:10),
  all(ring[primary == TRUE, prep] == 260810), all(ring[primary == FALSE, prep] == 260430))
old <- as.data.table(read_parquet("../investigations/acquisition/results/windows.parquet",
  columns = c("chrom", "start", "flag_k4", "flag_ring", "flag_both", "flag_ac_loss",
              "ring_pool", "ring_d", "gain11", "ring_tested", "distal")))
old[, `:=`(no_Ac_loss = !flag_ac_loss, gain_KR = gain11 & flag_both & !flag_ac_loss,
           distal_dual = gain11 & distal & !ring_tested & flag_both)]
setnames(old, c("flag_k4", "flag_ring", "flag_both"), c("k4", "ring", "both"))
current <- read_new("RING1B_windows.tsv.gz")
checks$ring <- check_columns(current, old, "mark assignment", c("chrom", "start"), fields = names(current))
far <- fread("18_local_rna/audit/gene_distance_decisions.tsv")
checks$dual <- check_columns(current[distal_dual == TRUE], far,
  "RNA starting population", c("chrom", "start"), fields = c("chrom", "start"))
cortical <- fread("93_rechecks/tables/cortex/window_decisions.tsv.gz")
checks$kr <- check_columns(current[gain_KR == TRUE], cortical[gain_KR_only == TRUE],
  "KR population", c("chrom", "start"), fields = c("chrom", "start"))

# Restore the claim list and search output without reading either as R inputs.
extract <- file.path("93_rechecks/tables/roles", "replication_passages.txt")
prior <- file.path(review, "results", "replication_language_hits.txt")
checks$hits <- check_columns(data.frame(text = readLines(extract)), data.frame(text = readLines(prior)),
                              "excerpt text including headers")
stopifnot(digest::digest(file = extract, algo = "sha256") == digest::digest(file = prior, algo = "sha256"))
rows <- read_new("review_rows.tsv")
stopifnot(nrow(rows) == 27L, all(rows$line == 45:71),
          !anyDuplicated(rows$line), sum(read_new("passage_counts.tsv")$shown) == 98L)
# Each row below points to its direct numerical evidence. Historical
# wording does not override the membership or version differences.
map <- data.frame(line = 45:71,
  location = c(rep("contacts/93b2", 3), "contacts/93b1", "rna/19p", rep("contacts/93c", 4),
               "contacts/93b1", rep("rna/18y", 5), rep("contacts/93e234", 3),
               rep("contacts/93d", 3), rep("contacts/93a", 2), rep("rna/16z", 4)))
map$evidence <- paste0("verification/", map$location, ".tsv")
stopifnot(all(file.exists(map$evidence)))
rows$evidence <- map$evidence[match(rows$line, map$line)]
write_precise(rows, file.path(v, "93f_rows.tsv"))
write_comparisons(checks, "93f.tsv")
