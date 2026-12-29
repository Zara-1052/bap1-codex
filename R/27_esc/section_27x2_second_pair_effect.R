# 27_esc/section_27x2_second_pair_effect.R
# Does adding the second H3K27me3 pair change the comparison between K36 response groups?
# Unit    one matched effect, a weighted arm or an individual genomic event
# Inputs  27i–m default and 13-file results, 27x1 pair identities
# Outputs effect differences, interval decisions and individual event transitions in tables/thirteen/impact
# From research/R in mariner_env run
# Rscript 27_esc/section_27x2_second_pair_effect.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
complete <- "27_esc/tables"
first <- file.path(complete, "thirteen")
out <- file.path(first, "impact")
dir.create(out, showWarnings = FALSE)
specifications <- c("50_all", "50_distinct", "25_all", "100_all")
fields <- c("width", "mode", "selection", "model", "summary")
direction <- function(low, high) fcase(low > 0, "positive", high < 0, "negative", default = "contains zero")

# 1. The K36 selection and balancing predictors use the same libraries
# whichever H3K27me3 pair count is available. Compare the full vectors
# before using a difference across designs as a sensitivity estimate.
measurements <- function(root, spec) {
  path <- file.path(root, "effects", paste0("conway_ev_", spec, "_effects.tsv.gz"))
  fread(path)[mark == "tri" & population == "all"]
}
same_groups <- function(spec) {
  file <- file.path("selection", paste0("conway_ev_", spec, "_all_weights.tsv.gz"))
  a <- fread(file.path(first, file))
  b <- fread(file.path(complete, file))
  if (!identical(a, b)) stop("Inspect assignments for ", spec)
  data.table(spec, assignments = nrow(a), models = uniqueN(a, by = c("selection", "model")),
             high = sum(a$high > 0), low = sum(a$low > 0))
}
identities <- rbindlist(lapply(specifications, same_groups))
print(identities)
fwrite(identities, file.path(out, "unchanged_weights.tsv"), sep = "\t")

# 2. With one observed pair, EV is its response. With two, EV is their
# equal-weight mean. Compare the estimate and the paired chromosome
# interval under the two rules. Report stop-at-13 minus reported-14.
small <- rbindlist(lapply(specifications, function(s) measurements(first, s)))
full <- rbindlist(lapply(specifications, function(s) measurements(complete, s)))
primary <- full[width == 50L & mode == "all" & selection %in% c("active_upper", "intergenic_upper") &
                model == "local" & summary == "ratio"]
print(primary[, .(selection, contrast, estimate, chr_low, chr_high)])
outcome <- c(fields, "n_site", "estimate", "chr_low", "chr_high")
before <- small[contrast == "EV", ..outcome]
after <- full[contrast == "EV", ..outcome]
pairs <- dcast(full[contrast != "EV"], width + mode + selection + model + summary ~ contrast,
               value.var = "estimate")
stopifnot(!anyDuplicated(before, by = fields), !anyDuplicated(after, by = fields))
impact <- merge(before, after, by = fields, all = TRUE, suffixes = c("_13", "_14"))
impact <- merge(impact, pairs, by = fields, all = TRUE)
stopifnot(nrow(impact) == nrow(before), nrow(impact) == nrow(after), all(impact$n_site_13 == impact$n_site_14),
          max(abs(impact$estimate_13 - impact$EV_1)) < 1e-10,
          max(abs(impact$estimate_14 - (impact$EV_1 + impact$EV_2) / 2)) < 1e-10)
impact[, c("difference", "sign_change") :=
         list(estimate_13 - estimate_14, sign(estimate_13) != sign(estimate_14))]
impact[, c("interval_13", "interval_14") :=
         list(direction(chr_low_13, chr_high_13), direction(chr_low_14, chr_high_14))]
impact[, interval_change := interval_13 != interval_14]
print(impact[, .(effects = .N, signs = sum(sign_change), intervals = sum(interval_change),
                 largest_change = max(abs(difference))), by = summary])
write_precise(impact, file.path(out, "effects.tsv"))

# 3. One observed pair also changes the definition of a reproducible
# gain. Under the contingency, every gain must agree with itself.
# With two pairs both must be informative and positive for gain_all.
read_event <- function(root, scale) {
  calls <- fread(file.path(root, "arms", paste0(scale, "_events.tsv.gz")))
  calls[, state := fcase(missing_pair, "missing", tie, "tie", gain, "gain", loss, "loss")]
  calls[, .(row, chrom, start, end, state, gain_all, loss_all, below_ten_reads)]
}
differences <- list()
for (scale in c("cpm", "rx")) {
  a <- read_event(first, scale)
  b <- read_event(complete, scale)
  stopifnot(all(a$gain_all == (a$state == "gain")), all(a$loss_all == (a$state == "loss")))
  both <- merge(a, b, by = c("row", "chrom", "start", "end"), all = TRUE, suffixes = c("_13", "_14"))
  stopifnot(nrow(both) == nrow(a), !anyNA(both), !anyDuplicated(both$row))
  differences[[scale]] <- both
}
changes <- rbindlist(differences, idcol = "scale")
transitions <- changes[, .(sites = .N, all_13 = sum(gain_all_13), all_14 = sum(gain_all_14),
                           lower_depth_13 = sum(below_ten_reads_13), lower_depth_14 = sum(below_ten_reads_14)),
                       by = .(scale, state_13, state_14)]
print(transitions)
fwrite(changes, file.path(out, "site_changes.tsv.gz"), sep = "\t")
fwrite(transitions, file.path(out, "transitions.tsv"), sep = "\t")

# 4. Retain both weighted denominators and the frequency difference.
# A single window can carry mass in both arms across selection splits.
read_rates <- function(x) fread(file.path(x, "arms/conway_ev_group_events.tsv"))
rates <- merge(read_rates(first), read_rates(complete),
               by = c("selection", "model", "contrast", "scale", "measure"), all = TRUE,
               suffixes = c("_13", "_14"))
stopifnot(all(rates$n_reps_13 == 1L), all(rates$n_reps_14 == 2L))
rates[, change_points := 100 * (diff_13 - diff_14)]
print(rates[measure == "gain", .(selection, scale, diff_13, diff_14, change_points)])
write_precise(rates, file.path(out, "weighted_events.tsv"))
cat("Saved paired effects and event consequences in", out, "\n")
