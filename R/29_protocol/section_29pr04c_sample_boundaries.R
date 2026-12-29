# 29_protocol/section_29pr04c_sample_boundaries.R
# Which samples would the competing stopping rules have enrolled?
# Unit    one accession in a planned cohort, with technical completion separate from analytic inclusion
# Inputs  29v03–12 paired library manifest, 29sh12c depletion roster, 27a and 27e EV runs
# Outputs case-specific availability, endpoints, paired eligibility and the EV contrast guard
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr04c_sample_boundaries.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
roster <- fread("27_esc/tables/sources/conway_libraries.tsv")
measured <- fread("27_esc/tables/species/assignment_totals.tsv")[reference == "full"]
paired <- fread("29_visibility/tables/availability.tsv")
depleted <- fread("29_shipman/tables/six_run_design.tsv")
limits <- fread(file.path(logs, "closeout_limits.tsv"))
dest <- file.path(out, "populations")
dir.create(dest, showWarnings = FALSE)

# 1. The earlier plan used all 16 neuronal H3K27me3 libraries and all
# six depletion-control profiles on both references. Identify each
# specimen before counting which mappings survived and which could
# be compared within age or paired correctly on both references.
terminal <- unique(limits$mask_terminal)
paired[, scheduled := .I <= match(terminal, run)]
paired[, balanced := sum(scheduled & completed) == 2L, by = .(stage, rep)]
paired[, age_analysis := scheduled & completed & balanced]
stopifnot(identical(paired$scheduled, paired$completed))
print(paired[, .(registered = .N, mapped = sum(completed), age_test = sum(age_analysis)),
             by = .(stage, condition)])
fwrite(paired, file.path(dest, "paired_reference.tsv"), sep = "\t")
depleted[, aligned_on_both := sum(retained) == 2, by = accession]
depleted[, counterpart := all(aligned_on_both), by = rep]
print(depleted[reference == "full", .(accession, rep, mark, aligned_on_both, counterpart)])
fwrite(depleted, file.path(dest, "depletion.tsv"), sep = "\t")

# 2. The E14 empty-vector series stopped at 14 available libraries.
# At 13, WT H3K27me3 replicate 2 had no paired KO. The sample can be
# counted for QC but must leave the paired contrast. The complete
# four-library decomposition is not supported until both pairs exist.
sizes <- c(13L, 14L, 29L, 43L, 49L, 61L)
stopifnot(identical(roster$step, seq_len(nrow(roster)) - 1L),
          identical(limits$esc_maximum, sizes[1:2]), !anyDuplicated(roster$gsm))
esc_membership <- function(n) {
  d <- roster[step < n, .(step, run = run_accession, gsm, cell, mark, rep, input_gsm, origin)]
  d[, c("planned", "observed") := list(n, run %in% measured$run)]
  stopifnot(all(d$input_gsm %in% d$gsm))
  d[, analysis := observed]
  if (n == 13L) {
    d[gsm == "GSM5315895", analysis := FALSE]
    stopifnot(d[analysis == FALSE, cell] == "vec_wt", d[analysis == FALSE, mark] == "tri",
              d[analysis == FALSE, rep] == 2L)
  }
  d[, ev_tri := analysis & mark == "tri" & cell %in% c("vec_wt", "vec_ko")]
  d
}
members <- rbindlist(lapply(sizes, esc_membership))
coverage <- members[, .(last = tail(run, 1L), mapped = sum(observed), missing = sum(!observed),
                        usable_in_ev = sum(analysis & cell %in% c("vec_wt", "vec_ko")),
                        paired_tri = sum(ev_tri) / 2L), by = planned]
coverage[, branch := c("ev", "ev", "first", "rescue", "aj", "all")]
coverage[, early_joint_call := branch == "ev"]
coverage[, joint_call := branch == "ev" & planned == 14L]
coverage[, can_run_joint := branch == "ev" & paired_tri == 2L]
coverage[, entire_branch_available := missing == 0L]
print(coverage)
print(members[planned == 13L & mark == "tri"])
fwrite(members, file.path(dest, "esc_membership.tsv"), sep = "\t")
fwrite(coverage, file.path(dest, "esc_endpoints.tsv"), sep = "\t")

# 3. Pair the measured change in source coverage with the corresponding
# program versions. The one earlier comparison that lacked the guard was
# only a proposed call at 13. No joint estimate was measured on 13 files.
changes <- fread(file.path(out, "driver_versions.tsv"))
evidence <- coverage[branch == "ev"]
schedule <- rbind(
  evidence[, .(version = 14L, planned, requested = early_joint_call, supported = can_run_joint)],
  evidence[, .(version = 15L, planned, requested = joint_call, supported = can_run_joint)])
schedule[changes, on = "version", source := i.source]
schedule[, would_stop := requested & !supported]
print(schedule)
fwrite(schedule, file.path(dest, "joint_guard.tsv"), sep = "\t")
cat("Saved read support and comparison eligibility in", dest, "\n")
