# Rscript verification/contacts/check_93c.R
# All membership, assay, direction and identity decisions must be exact.
# Direct pool effects use identical observed counts (5e-12 absolute).
# Weights use 1e-12, as for 48f. Repeat the archived four and five place
# reports exactly, and also record the unrounded differences. Check the
# ten-significant-digit 48g handoff separately at its own printed precision.
source("verification/contacts/compare.R")
source("shared/decimal_input.R")
data <- "93_rechecks/tables/inside"
read_new <- function(f) fread(file.path(data, f))
source_dir <- "../reviews/opus_audit/astra_unreviewed"
archive <- function(f) fread(file.path(source_dir, "results", f))
block_file <- "../investigations/inside_genes/results/dna.parquet"
blocks <- as.data.table(read_parquet(block_file))
orig <- as.data.table(tsv_decimal("../investigations/polycomb/results/within_orientation_initial_pairs.tsv.gz"))
checks <- list()

# Independently match both possible keys and derive the set of excluded genes.
match_by <- function(key, side) {
  keys <- paste(blocks$id, blocks[[key]])
  stopifnot(!anyDuplicated(keys))
  match(paste(orig$id, orig[[side]]), keys)
}
i <- match_by("block", "high")
j <- match_by("block", "low")
ordinal <- match_by("ordinal", "high")
expect <- orig[, .(id, split, high, low)]
expect[, `:=`(as_ordinal = blocks$internal[ordinal], as_block = blocks$internal[i])]
checks$key <- check_columns(read_new("key_lookup.tsv.gz"), expect, "block or ordinal", c("id", "split"))
allowed <- with(blocks, n >= 20 & !cre & !artifact & !gap)
failed <- unique(orig$id[!(allowed[i] & allowed[j])])
decisions <- rbindlist(list(high = cbind(orig[, .(id, split)], blocks[i, .(block, name, chrom, internal, n, gap, cre, artifact)]),
                            low = cbind(orig[, .(id, split)], blocks[j, .(block, name, chrom, internal, n, gap, cre, artifact)])),
                       idcol = "side")
decisions[, `:=`(absent = is.na(n), supported = !is.na(n) & n >= 20, flagged = cre | artifact | gap,
                 passed = !is.na(n) & n >= 20 & !cre & !artifact & !gap, retain = !(id %in% failed))]
checks$decisions <- check_columns(read_new("decisions.tsv.gz"), decisions, "high and low decisions",
                                   c("id", "split", "side"))
kept <- !(orig$id %in% failed)
p <- orig[kept]
p[, split_weight := weight / sum(weight), by = split]
p[, pooled_weight := weight / sum(weight)]
x <- read_new("pool_changes.tsv.gz")
setorder(x, form, split, id)
forms <- c("T", "M", "H", "S")
for (f in 0:15) blocks[[paste0("S", f)]] <-
   100 * blocks[[paste0("H", f)]] / (blocks[[paste0("H", f)]] + blocks[[paste0("M", f)]])
for (f in forms) {
  ref <- p[, .(split, id, high, low, weight, split_weight, pooled_weight)]
  details <- list()
  for (control in c(8, 10, 9, 11, 0, 2, 1, 3)) {
    diff <- blocks[[paste0(f, control + 4)]] - blocks[[paste0(f, control)]]
    key <- paste0(ifelse(control < 8, "s", "b"), 1 + control %% 2, "_", control, "_", control + 4)
    ref[[key]] <- diff[i[kept]] - diff[j[kept]]
    if (control >= 8) details[[key]] <- cbind(high = diff[i[kept]], low = diff[j[kept]])
  }
  adult <- Reduce("+", details) / 4
  ref$adult_high <- adult[, "high"]
  ref$adult_low <- adult[, "low"]
  checks[[f]] <- check_columns(x[form == f], ref, paste(f, "contributions"), c("id", "split"),
    tolerance = 5e-12, exact = c("high", "low"))
  checks[[paste0(f, "_weight")]] <- check_columns(x[form == f], ref, paste(f, "assignment weights"),
    c("id", "split"), c("weight", "split_weight", "pooled_weight"), tolerance = 1e-12)
  ref$effect <- adult[, "high"] - adult[, "low"]
  gene <- ref[, .(equal = mean(effect), reweighted = weighted.mean(effect, split_weight),
                  pooled = weighted.mean(effect, weight)), by = id]
  observed <- read_new("directions.tsv.gz")[form == f]
  checks[[paste0(f, "_means")]] <- check_columns(observed, gene, paste(f, "gene directions"),
    "id", tolerance = 1e-9)
  stopifnot(all(sign(observed$pooled) == sign(observed$from_48g)))
  for (field in c("equal", "reweighted", "pooled")) {
    before <- gene[[field]][match(observed$id, gene$id)]
    stopifnot(all(sign(before) == sign(observed[[field]])))
  }
}
counts <- read_new("gene_counts.tsv")
checks$unweighted <- check_columns(counts[method == "equal"],
  archive("inside_genes_gene_counts.tsv"), "equal assignment directions", "form")
checks$weighted <- check_columns(counts[method == "reweighted"],
  archive("inside_genes_gene_counts_weighted.tsv"), "weighted directions", "form",
  fields = c("positive", "negative"))
first <- read_new("assignment_estimates.tsv")
old <- archive("inside_genes_L1.tsv")
checks$review <- check_columns(first, old, "per assignment unrounded", c("form", "set"), tolerance = 5e-6)
checks$written <- check_columns(first[, .(set, form, estimate = round(estimate, 5),
   lo = round(lo, 5), hi = round(hi, 5))], old, "per assignment printed", c("form", "set"))
for (version in c("L1", "L1b")) {
  txt <- readLines(file.path(source_dir, "logs", paste0("inside_genes_", version, ".log")))
  start <- grep("^ +form +high +low", txt)
  arms <- read.table(text = txt[start + 1:4], col.names = c("row", "form", "high", "low"))
  measured <- read_new("assignment_omissions.tsv")[drop == "full",
    .(form, high = round(adult_high, 4), low = round(adult_low, 4))]
  checks[[version]] <- check_columns(measured, arms, paste("arms",version), "form", c("high", "low"))
  key <- read_new("key_match.tsv")
  for (label in c("block", "ordinal")) {
    test <- as.numeric(sub("^.*: ", "", grep(paste0("^",label," fraction"), txt, value = TRUE)))
    stopifnot(length(test) == 1L, test == round(key[key == paste0("as_", label), fraction], 4))
  }
  reported <- as.numeric(sub("^.*fraction ", "", grep("^mean retained", txt, value = TRUE)))
  stopifnot(reported == round(mean(read_new("retained_weights.tsv")$fraction), 4))
}

# Reread the archived ten-digit handoff to isolate its effect. Normalize
# the same set of fixed gene weights once per omission as the verifier did.
g <- as.data.table(tsv_decimal("../investigations/inside_genes/results/primary_per_gene.tsv.gz"))
frozen <- rbindlist(lapply(c("T", "M", "H", "share"), function(f) {
  value <- g[[paste0("adult_", f)]]
  estimate <- function(keep) sum(g$high[keep] * value[keep]) / sum(g$high[keep])
  full <- estimate(rep(TRUE, nrow(g)))
  omitted <- vapply(sort(unique(g$chrom)), function(chr) estimate(g$chrom != chr), numeric(1))
  half <- qt(.975, 18) * sqrt(18 / 19 * sum((omitted - mean(omitted))^2))
  data.frame(form = f, estimate = full, lo = full - half, hi = full + half, genes = length(value),
             n_pos = sum(value > 0), n_neg = sum(value < 0))
}))
prior <- fread(file.path(source_dir, "verify/results/inside_genes_pergene.tsv"))
checks$frozen <- check_columns(frozen, prior, "ten-digit gene handoff", "form",
  tolerance = 1e-12, exact = c("genes", "n_pos", "n_neg"))
# The unrounded handoff retains extra precision in both weight and effect.
# Allow the study's absolute/relative TSV rounding criteria for these inputs.
checks$inputs <- check_columns(fread("48_inside_genes/connected/primary_per_gene.tsv.gz"), g,
  "R and archived gene table", "id", c("name", "chrom", "high", "low", "adult_T", "adult_H",
  "adult_M", "adult_share"), tolerance = 2e-9, relative = 5.1e-10)
checks$connected <- check_columns(read_new("gene_estimates.tsv"), prior, "R gene handoff", "form",
  tolerance = 2e-9, relative = 5.1e-10, exact = c("genes", "n_pos", "n_neg"))
print(read_new("directions.tsv.gz")[, .(changed = sum(changed_by_weights),
      normalization_flips = sum(changed_by_normalization),
      max_abs_pooled_minus_48g = max(abs(pooled - from_48g))), by = form])
write_comparisons(checks, "93c.tsv")
