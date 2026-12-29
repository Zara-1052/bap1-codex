# Rscript verification/contacts/check_93e234.R
# Exact individual biomolecule counts, positions, code assignments and
# eligibility. Allow 1e-12 for decimal conversion and ordinary means,
# 1e-9 absolute plus 1e-14 relative for sums of up to millions of points,
# 1e-10 for least squares via QR instead of SVD. Compare displayed decimals
# exactly and record the larger decimal-presentation effects separately.
source("verification/contacts/compare.R")
source("shared/formats.R")
v <- "verification/contacts"
rerun <- file.path(v, Sys.getenv("BAP1_REVIEW_COPY", "93e_replay"))
audit <- "../reviews/opus_audit/astra_unreviewed"
prior <- file.path(audit, "results")
out <- "93_rechecks/tables/cerebellum"
read_new <- function(f) fread(file.path(out, f))
checks <- list()

# The redirected program retained intermediate identities without changing
# any saved numerical table. Confirm all four frozen outputs byte-for-byte.
files <- list.files(prior, "^cerebellar_dnmt.*\\.tsv$")
hashes <- function(directory) vapply(file.path(directory, files),
  function(p) digest::digest(file = p, algo = "sha256"), "", USE.NAMES = FALSE)
repeat_digest <- data.frame(file = files, prior = hashes(prior), replay = hashes(rerun))
write_precise(repeat_digest, file.path(v, "93e_replay.tsv"))
stopifnot(length(files) == 4L, all(repeat_digest$prior == repeat_digest$replay))
for (chr in paste0("chr", 1:19)) {
  observed <- readRDS(file.path(out, "observed", paste0(chr, ".rds")))
  for (lib in c("flox1", "flox2", "del1", "del2")) {
    expected <- read_npz(file.path(rerun, paste0(chr, "_", lib, ".npz")))
    reference <- data.frame(position = expected$position, plus_m = expected$modified[, 1],
      minus_m = expected$modified[, 2], plus_n = expected$coverage[, 1],
      minus_n = expected$coverage[, 2], T = expected$T)
    checks[[paste(chr, lib)]] <- check_columns(observed[[lib]], reference, paste("strand", chr, lib),
      keys = "position", tolerance = 1e-12, exact = c("plus_m", "minus_m", "plus_n", "minus_n"))
  }
}
totals <- read_new("chromosome_totals.tsv")
earlier <- fread(file.path(rerun, "totals.tsv"))
checks$totals <- check_columns(totals[group %in% earlier$group], earlier, "chromosome counts and sums",
  c("chrom", "lib", "group", "screen"), tolerance = 1e-9, relative = 1e-14, exact = "n")
mean_table <- dcast(read_new("library_means.tsv"), group ~ lib, value.var = "percent")
total <- read_new("total_effects.tsv")
for (kind in c("libmeans", "T")) {
  label <- paste0("cerebellar_dnmt_", kind, ".tsv")
  previous <- fread(file.path(prior, label))
  measured <- if (kind == "T") total[group %in% previous$group, .(group, effect = estimate, lo, hi)] else
      mean_table[group %in% previous$group]
  checks[[kind]] <- check_columns(measured, previous, paste("unrounded", kind), "group", tolerance = 5e-5)
  for (f in setdiff(names(previous), "group")) set(measured, j = f, value = round(measured[[f]], 4))
  checks[[paste0(kind, "_rounded")]] <- check_columns(measured, previous, paste("displayed", kind), "group")
}
full <- fread("59_cerebellar_dnmt/report/total_by_group.tsv")[group %in% c("all", "gain", "loss", "stable")]
full[group == "all", group := "all_clean"]
full[group == "stable", group := "stable_T_wide"]
setnames(full, c("value","deletion1", "deletion2"), c("estimate", "del1", "del2"))
checks$restored <- check_columns(merge(total, mean_table, by = "group")[group %in% full$group],
  full, "restored study mask", "group", tolerance = 1e-12)

# Inspect the historical paired samples and regression inputs before
# comparing coefficient summaries and leave-one-chromosome-out intervals.
design <- read_new("design.tsv.gz")
design[, y := strand_gap]
old_design <- fread(file.path(rerun, "paired.tsv.gz"))
checks$paired <- check_columns(design, old_design, "paired design", c("chrom", "position", "lib", "screen"),
                                tolerance = 1e-12)
word_scores <- fread("59_cerebellar_dnmt/tables/scores.tsv.gz")
checks$scores <- check_columns(word_scores, fread("../investigations/cerebellar_dnmt/results/scores.tsv.gz"),
    "oriented scores", "code", tolerance = 1e-12, exact = "comp")
omissions <- read_new("slope_omissions.tsv")[drop != "full", .(chrom = drop, effect)]
checks$omitted <- check_columns(omissions, fread(file.path(rerun, "leave_out.tsv")),
    "slope omissions", "chrom", tolerance = 1e-10)
slopes <- read_new("slopes.tsv.gz")[drop == "full"]
saved <- fread(file.path(prior, "cerebellar_dnmt_slope.tsv"))
saved_json <- jsonlite::fromJSON(gsub("'", '"', saved$per_screen_lib, fixed = TRUE))
slope_table <- rbindlist(lapply(names(saved_json), function(lib) {
  d <- unlist(saved_json[[lib]])
  data.frame(lib = lib, screen = as.integer(names(d)), slope = as.numeric(d))
}))
checks$slopes <- check_columns(slopes, slope_table, "16 fitted A slopes", c("lib", "screen"), tolerance = 1e-10)
interval <- read_new("slope_interval.tsv")[, .(effect = estimate, lo, hi)]
checks$interval <- check_columns(interval, saved, "corrected paired interval", fields = c("effect", "lo", "hi"),
                                 tolerance = 1e-10)

# Two failed grid checks precede the first completed historical fit. Only
# the printed coefficient intervals and sample counts survive in that log.
historical <- fread("93_rechecks/historical/score_correction.tsv")
change <- fread("93_rechecks/historical/library_change.tsv")
for (version in c("double_difference", "single_strand_units")) {
  log <- if (version == "double_difference") "cerebellar_dnmt.log" else "cerebellar_dnmt_rerun.log"
  txt <- readLines(file.path(audit, "logs", log))
  stmt <- grep("^A slope deletion", txt, value = TRUE)
  numbers <- as.numeric(strsplit(gsub("[,\\[\\]]", "", sub("^.*: ", "", stmt), perl = TRUE), " ")[[1]])
  version_id <- version
  estimate <- as.numeric(historical[historical$version == version_id, .(estimate, lo, hi)])
  checks[[version]] <- check_columns(data.frame(value = round(estimate, 2)),
    data.frame(value = numbers), paste(version, "logged interval"))
  field <- if (version == "double_difference") "initial" else "corrected"
  recorded <- grep("^per-library A", txt, value = TRUE)
  values <- unlist(jsonlite::fromJSON(gsub("'", '"', sub("^.*: \\{", "{", recorded), fixed = TRUE)))
  checks[[paste(version, "library")]] <- check_columns(
     change[, .(lib, value = round(get(field), 2))],
     data.frame(lib = names(values), value = unname(values)), paste(version, "per-library A"), "lib")
  start <- grep("^paired dyads per lib", txt)
  support <- read.table(text = txt[start + 2:5], col.names = c("lib", "11", "12", "21", "22"),
                        check.names = FALSE)
  checks[[paste(version, "pairs")]] <- check_columns(
    dcast(slopes, lib ~ screen, value.var = "n"), support, paste(version, "paired counts"), "lib")
}
differences <- fread("93_rechecks/historical/slope_change.tsv.gz")
stopifnot(nrow(differences) == 320L, !any(differences$sign_changed),
          all(differences$n_initial == differences$n_corrected))
print(differences[, .(largest_scale_residual = max(abs(scaling_residual)),
                       largest_fit_difference = max(abs(adj_r2_initial - adj_r2_corrected)))])
write_comparisons(checks, "93e234.tsv")
