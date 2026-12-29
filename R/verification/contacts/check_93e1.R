# Rscript verification/contacts/check_93e1.R
# After replay_93e.py. Exact membership, position, count, code and bit
# checks on all autosomes, before reference and fresh effects are compared.
source("shared/formats.R")
source("verification/contacts/compare.R")
v <- "verification/contacts"
rerun <- file.path(v, Sys.getenv("BAP1_REVIEW_COPY", "93e_replay"))
old <- "../reviews/opus_audit/astra_unreviewed"
results <- "93_rechecks/tables/cerebellum"
read_new <- function(name) fread(file.path(results, name))
checks <- list()
grids <- read_new("grids.tsv")
formerly <- readLines(file.path(old, "logs/cerebellar_dnmt.log"))
shape_failures <- grep("operands could not be broadcast together", formerly, value = TRUE)
stopifnot(length(shape_failures) == 2L)
failures <- grids[chrom == "chr1", .(assumption = c("count mask", "track mask"),
  first_grid = c(integer_common, track_common), second_grid = rep(sequence_common, 2),
  mismatch = c(count_extras, track_extras))]
for (i in seq_len(2)) {
  shape <- sprintf("shapes (%d,) (%d,)", failures$first_grid[i], failures$second_grid[i])
  if (!grepl(shape, shape_failures[i], fixed = TRUE)) stop(shape, " absent from historical log")
}
write_precise(failures, file.path(v, "93e1_failures.tsv"))
print(failures)

# The retired attempts left an assertion and array lengths, without a copy
# of the failed program. Inspect the actual count and track differences.
exceptions <- read_new("grid_exceptions.tsv")
stopifnot(nrow(exceptions) == sum(grids$count_extras + grids$track_extras),
          !anyDuplicated(exceptions, by = c("chrom", "position")), all(exceptions$count != exceptions$track))
checks$raw <- check_columns(grids[, .(chrom, common = integer_common)],
                            fread("93_rechecks/tables/sites/support.tsv"),
                            "integer grid", "chrom", "common")
screens <- c("11", "12", "21", "22")
groups <- c("gain", "loss", "all_clean", "stable_clean", "stable_wide")
for (chr in paste0("chr", 1:19)) {
  captured <- read_npz(file.path(rerun, paste0(chr, ".npz")))
  words <- readRDS(file.path("53_sequence/grid", paste0(chr, ".rds")))
  exact <- readRDS(file.path("53_sequence/agreement", paste0(chr, ".rds")))
  size <- grids[chrom == chr, sequence_common]
  stopifnot(length(words$pos) == size, length(exact) == size)
  little <- as.vector(matrix(c(exact, rep(FALSE, (-size) %% 8L)), nrow = 8L)[8:1, ])[seq_len(size)]
  for (tag in c("position", "good", "little", "okcode", "codes", "shifted")) {
    value <- switch(tag, position = words$pos, good = exact, little = little,
                    okcode = words$codes >= 0 & words$shifted >= 0, words[[tag]])
    different <- which(value != captured[[tag]])
    if (length(different)) {
      i <- different[1]
      print(data.frame(chr, index = i, position = words$pos[i], tag, value = value[i], old = captured[[tag]][i]))
      stop("Sequence discrepancy")
    }
    stopifnot(length(value) == length(captured[[tag]]), !anyNA(value), !anyNA(captured[[tag]]))
    checks[[paste(chr, tag)]] <- data.table(stage = paste(chr, "site assignments"), field = tag,
      n = as.integer(size), missing = 0L, abs_tol = 0, rel_tol = 0, max_abs = 0, different = 0L,
      failures = 0L, row = NA_integer_, record = "")
  }
  tile <- readRDS(file.path(results, "windows", paste0(chr, ".rds")))
  expected <- as.data.frame(captured[c("start", "n", "wide", as.vector(outer(groups, screens, paste0)))])
  checks[[paste(chr, "membership")]] <- check_columns(tile, expected, paste(chr, "review membership"), "start")
  # Compare the corrected care around exclusions and the total-vs-typed
  # distinction with the study's independent assignment at every window.
  study <- readRDS(file.path("53_sequence/populations", paste0(chr, ".rds")))
  expected <- data.frame(start = study$windows$start)
  for (key in screens) {
    expected[[paste0("stable_T_wide", key)]] <- study$masks[[paste0("stable", key)]]
    for (label in c("gain", "loss")) {
      name <- paste0(label, key)
      expected[[name]] <- study$masks[[name]]
    }
  }
  checks[[paste(chr, "study")]] <- check_columns(tile, expected, paste(chr, "study membership"), "start")
  cat(chr, length(words$pos), "sites", nrow(tile), "windows\n")
}
eligibility <- read_new("eligibility.tsv")
checks$review <- check_columns(eligibility[group %in% groups],
  fread(file.path(old, "results/cerebellar_dnmt_counts.tsv")), "20 support records", c("screen", "group"))
study <- fread("59_cerebellar_dnmt/tables/eligible.tsv")[group %in% c("all", "gain", "loss", "stable")]
study[, group := fcase(group == "all", "all_clean", group == "stable", "stable_T_wide", default = group)]
checks$study <- check_columns(eligibility[group %in% study$group, .(group, screen, windows, grid, exact = exact_big)],
                              study, "16 study support records", c("screen", "group"))
write_comparisons(checks, "93e1.tsv")
