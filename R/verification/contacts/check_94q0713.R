# Rscript verification/contacts/check_94q0713.R
# Compare to pre-formatting values captured by replay_94_numbers.py.
# 1e-12 absolute covers group summation and double conversion on the
# 0–100 percent and log2 scales. Require exact statuses and displays.
source("verification/contacts/compare.R")
v <- "verification/contacts"
frozen <- file.path(v, Sys.getenv("BAP1_CLAIM_COPY", "94q_replay"))
audit <- "../reviews/opus_audit/factcheck"
out <- "94_claims/tables/numbers"
hist <- "94_claims/historical"
x <- fread(file.path(out, "comparison.tsv"))
status <- fread(file.path(out, "decisions.tsv"))
old <- fread(file.path(frozen, "values.tsv"))
printed <- fread(file.path(audit, "recompute.tsv"))
stopifnot(identical(unname(tools::md5sum(file.path(frozen, "recompute.tsv"))),
                    unname(tools::md5sum(file.path(audit, "recompute.tsv")))))
checks <- list()
keys <- c("id", "component")
checks$numbers <- check_columns(x, old, "all inputs to the rounding checks", keys,
             c("then", "stated"), tolerance = 1e-12, exact = "stated")
checks$places <- check_columns(x[!is.na(stated)], old[!is.na(stated)],
   "original declared precision", keys, "digits")
checks$statuses <- check_columns(status, printed, "67 final audit decisions", "id", fields = "status")
crosswalk <- merge(x, printed[, .(id, where, report = stated, review = recomputed, status, source)], by = "id")
stopifnot(nrow(crosswalk) == nrow(old))
write_precise(crosswalk, file.path(v, "94q12_sources.tsv"))
# Check all four regression cells, beyond the two displayed in prose.
own <- fread(file.path(out, "RNA_conditioning.tsv"))
own[, `:=`(genes = ifelse(model == "full", "all genes", "no own ub-up within 5 kb"),
            coef = round(estimate, 4), se = round(se, 4))]
checks$rna <- check_columns(own, fread(file.path(frozen, "map_rna_own.tsv")),
                           "map model handoff", c("map", "genes"))
log <- readLines(file.path(audit, "logs/recompute.log"))
start <- grep("^ +id +stated +recomputed +status", log)
stopifnot(length(start) == 1L)
first <- trimws(log[start + 1:65])
first_ids <- sub(" +.*", "", first)
first_status <- sub("^.* ", "", first)
checks$first <- check_columns(fread(file.path(hist, "earlier_decisions.tsv")),
   data.table(id = first_ids, status = first_status), "earlier 65 decisions", "id")
stopifnot(any(grepl("ValueError: Format specifier missing precision", log, fixed = TRUE)))
combined <- fread(file.path(hist, "combined_precision.tsv"))
for (name in c("comparators_dates", "fig1M")) {
  cells <- combined[earlier_group == name]
  if (name == "fig1M") setorder(cells, component, earlier_digits)
  line <- strsplit(first[first_ids == name], " +")[[1]]
  for (pair in list(c("stated", "2"), c("then", "3"))) {
    parsed <- as.numeric(strsplit(line[as.integer(pair[2])], ";", fixed = TRUE)[[1]])
    observed <- round(cells[[pair[1]]], if (pair[1] == "stated") cells$earlier_digits else 4L)
    checks[[paste(name, pair[1])]] <- check_columns(data.frame(value = observed),
      data.frame(value = parsed), paste(name, pair[1]))
  }
}
# Preserve the initial scale error before the corrected ESC lookup.
follow <- fread(file.path(audit, "verify/v_fc4_rounding.tsv"), colClasses = "character")
check <- fread(file.path(out, "two_decimals.tsv"))
target <- data.table(stated = as.numeric(chartr("−", "-", ifelse(follow$stated == "n/a", NA, follow$stated))),
  source_value = as.numeric(follow$source_value), once = as.numeric(follow$round2),
  matched = as.logical(follow$stated_is_correct_rounding))
check[, source_value := round(source, 5)]
checks$round <- check_columns(check, target, "seventeen precision checks")
stopifnot(sum(check$possible_double_rounding) == 6L)
initial <- fread(file.path(hist, "mixed_scales.tsv"))[version == "mixed"]
logs <- readLines(file.path(audit, "verify/logs/v_fc4_rounding.log"))
wrong <- grep("lab-scale DiffBind lost peaks", logs, value = TRUE)[1]
stopifnot(grepl(sprintf("%+.5f", initial$down), wrong, fixed = TRUE),
          any(grepl("Empty DataFrame", logs, fixed = TRUE)))
# The bound in FC7 uses the mutant's intergenic class. Evaluate the
# five interior points and the additional upper point at bound minus 1e-9.
sweep <- fread(file.path(out, "IgG_sweep.tsv"))
observed <- sweep[2:7, .(background_fraction = round(b, 5), difference = round(difference, 3),
                         intergenic_mutant = round(intergenic_mutant, 5),
                         genic_mutant = round(genic_mutant, 4))]
process <- readLines(file.path(audit, "verify/logs/v_process_checks.log"))
sweep_text <- grep("^b=.*signal", process, value = TRUE)
extract <- function(line) {
  value <- as.numeric(regmatches(line, gregexpr("[+-]?[0-9]+[.][0-9]+", line, perl = TRUE))[[1]])
  stopifnot(length(value) == 4)
  as.list(setNames(value, names(observed)))
}
checks$limit <- check_columns(observed, rbindlist(lapply(sweep_text, extract)), "equal-fraction sweep", "background_fraction")
limits <- fread(file.path(out, "IgG_bounds.tsv"))
stopifnot(round(min(limits$control), 4) == .6616, round(min(limits$mutant), 4) == .6077,
          limits$class[which.min(limits$mutant)] == "quiet_inter")
# Connect the record of the alternate calculations to the exact rerun.
earlier <- fread(file.path(out, "offsets_by_date.tsv"))[mark == "H2AK119ub" & version == "earlier"]
txt <- readLines(file.path(audit, "logs/extra_checks.log"))
for (i in seq_len(nrow(earlier))) {
  z <- earlier[i]
  logged <- grep(paste0("^", z$date, " n="), txt, value = TRUE)
  stopifnot(length(logged) == 1L, grepl(sprintf("%.4f", z$log_of_means), logged, fixed = TRUE),
            grepl(sprintf("%.4f", z$mean_of_logs), logged, fixed = TRUE))
}
peaks <- fread(file.path(out, "peak_estimators.tsv"))
for (m in c("depth", "depth_plus_offset", "track")) {
  entry <- peaks[method == m]
  line <- grep(switch(m, depth = "^depth ov_up", depth_plus_offset = "^depth \\+ offset:", track = "^lab_trace lab_rnorm"),
               logs, value = TRUE)
  stopifnot(length(line) == 1L, grepl(sprintf("%.4f", entry$up), line, fixed = TRUE),
            grepl(sprintf("%.4f", entry$down), line, fixed = TRUE))
}
print(x[, .(components = .N, revised_print = sum(visible_change), sign_changed = sum(sign_change)), by = section])
write_comparisons(checks, "94q0713.tsv")
