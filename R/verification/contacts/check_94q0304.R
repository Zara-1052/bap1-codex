# Rscript verification/contacts/check_94q0304.R
# Compare every raw count, readable denominator and unique sample identity.
# Recalculate the diagnostic denominator alternatives from frozen raw inputs.
# Compare rendered decimals exactly and unrounded arithmetic to 1e-12.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
out <- "94_claims/tables/me3"
review <- "../reviews/opus_audit/factcheck"
read_new <- function(name) fread(file.path(out, name), colClasses = list(character = "date"), showProgress = FALSE)
prior <- "investigations/ub_composition/other_assays/results"
source_table <- function(f) as.data.table(archive_table("9f8c747", file.path(prior, f)))
checks <- list()
core <- c("quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only")
counts <- rbindlist(lapply(c("P12", "adult"), function(age)
  source_table(paste0("counts_H3K27me3_", age, "_pairs.tsv"))))
fresh <- read_new("counts.tsv")[start_rule == "as_read"]
setnames(fresh, c("library", "n_raw", "n_mapq30", core, "unreadable", "ov_up", "ov_down"),
   c("sample", "n_all", "n_q30", paste0("n_", c(core, "unreadable", "ov_up", "ov_down"))))
fields <- intersect(names(fresh), names(counts))
checks$counts <- check_columns(fresh, counts, "all P12 and adult fragments", "sample", fields)
w <- read_new("library_shares.tsv")[start_rule == "as_read"]
for (rule in unique(w$policy)) {
  numerator <- if (rule == "all_q30_with_duplicates") "dup_n_" else "n_"
  denom <- switch(rule, readable_unique = counts$n_unique - counts$n_unreadable,
                  all_unique = counts$n_unique, counts$n_q30)
  use <- c(core, "ov_up", "ov_down")
  raw <- counts[, paste0(numerator, use), with = FALSE]
  setnames(raw, use)
  raw <- as.data.table(as.matrix(raw) / denom)
  raw[, `:=`(depth = denom, library = counts$sample, quiet = quiet_inter + quiet_genic,
             bound_all4 = ub_other + active + bivalent + me3_only, me3_bound = me3_only + bivalent)]
  checks[[rule]] <- check_columns(w[policy == rule], raw, rule, "library", tolerance = 1e-12, exact = "depth")
}

early <- read_new("pair_changes.tsv")[policy == "readable_unique" & stage == "P12" & start_rule == "as_read"]
record <- fread(file.path(review, "verify/v_fc1_p12_me3.tsv"))
for (col in setdiff(names(record), "pair")) set(early, j = col, value = round(early[[col]], 5))
checks$published <- check_columns(early, record, "original P12 pair report", "pair")
txt <- readLines(file.path(review, "verify/logs/v_fc1_p12_me3.log"))
rows <- grep("^control enrichment over territory", txt, value = TRUE)
enrichment <- rbindlist(lapply(rows, function(line) {
  z <- unlist(jsonlite::fromJSON(chartr("'", '"', sub("^.*: \\{", "{", line))))
  data.table(class = sub(":.*", "", sub("^.*, ", "", sub(": \\{.*", "", line))),
             pair = names(z), value = unname(z))
}))
checks$enrichment <- check_columns(fread(file.path(out, "control_enrichment.tsv"))[, .(class, pair, value = round(enrichment, 2))],
                            enrichment, "control enrichment", c("class", "pair"))

# Check the P12 readout in the first review, which was rounded from the
# six-significant-digit unit table, then printed to three decimal places.
units <- source_table("unit_effects.tsv")[route == "pairs" & dedup == "unique"]
initial <- readLines(file.path(review, "logs/extra_checks.log"))
start <- grep("^## 8\\.", initial)
table <- read.table(text = initial[start + 1:5], header = TRUE)
v <- units[assay == "H3K27me3_P12" & unit_type == "pair", names(table), with = FALSE]
for (col in setdiff(names(table), "unit")) set(v, j = col, value = round(v[[col]], 3))
checks$readout <- check_columns(v, table, "P12 extra-check log", "unit")
p12 <- read_new("pair_changes.tsv")[stage == "P12" & start_rule == "as_read" & policy == "readable_unique"]
setnames(p12, c("pair", "bound_all4"), c("unit", "bound"))
for (col in setdiff(names(table), "unit")) set(p12, j = col, value = round(p12[[col]], 3))
checks$raw_log <- check_columns(p12, table, "P12 log from unrounded counts", "unit")

# Compare every logged adult unit and all four pair/date exclusions.
adult <- units[assay == "H3K27me3_adult", .(unit_type, label = unit, me3_only, quiet, me3_only_minus_quiet)]
measured <- read_new("adult_units.tsv")
for (col in c("me3_only", "quiet", "me3_only_minus_quiet"))
  set(measured, j = col, value = as.numeric(sprintf("%.6g", measured[[col]])))
checks$adult <- check_columns(measured, adult, "adult six-digit units", c("unit_type", "label"))
exclusion <- fread(file.path(out, "adult_without_July.tsv"))[precision == "six_digits"]
log <- readLines("../reviews/opus_audit/final_factcheck/logs/h3k27me3_without_cre_pair.log")
render <- function(x) sprintf("%-4s %-22s all %+.3f  without 2024-07-25 %+.3f  (n %d -> %d)",
                 x$unit_type, x$outcome, x$all_units, x$without_July_pair, x$n, x$retained)
checks$omit <- check_columns(data.frame(text = sort(render(exclusion))), data.frame(text = sort(log)),
                              "reported July exclusions")
print(fread(file.path(out, "alternative_denominators.tsv"))[, .(flips = sum(sign_changed),
   biggest_change = max(abs(difference))), by = .(policy, start_rule)])
write_comparisons(checks, "94q0304.tsv")
