source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_protocol/tables"
study <- "../investigations/polycomb"
logs <- file.path(study, "logs")
archive <- file.path(reference, "records")
source("29_protocol/command_words.R")
fresh <- function(name) read_history(file.path(out, paste0(name, ".tsv")))
prior <- function(name) read_history(file.path(archive, paste0(name, ".tsv")))
normalize_flags <- function(d, cols) {
  for (x in cols) d[, (x) := toupper(get(x))]
  d
}

# 1. Every printed command has its exact multiplicity, normalized key
# and latest successful example recomputed from execution headers.
audit <- fresh("rebuild_audit")
target <- prior("rebuild_audit")
compare_tables("29pr04_calls", audit, target, c("proposal", "step"))
stopifnot(identical(target$step, audit$step), identical(target$proposal, audit$proposal))
current <- fresh("final_commands")
earlier <- prior("final_commands")
# The old manual explanation is retained in the source table. Compare
# every derived field including the order of the multiple log references.
compare_tables("29pr05_final", current, earlier[, !"note"], "step")
stopifnot(identical(current$step, earlier$step))
print(current[, .N, by = status])

# 2. The original plan output is reproduced separately with all actions
# disabled. Compare literal arguments, order, step labels and stop text.
where <- "verification/chromatin/driver_history"
from_script <- record(where, "all_phases.tsv.gz")
printed <- fresh("planned_calls")
mapping <- data.table(plan = c("initial", "closeout", "before_endpoint", "without_workbook", "final"),
                      edition = c(1L, 4L, 6L, 9L, 17L))
differences <- list()
for (i in seq_len(nrow(mapping))) {
  label <- mapping$plan[i]
  transcript <- paste0("rebuild_plan_", label, ".txt")
  calls <- from_script[version == mapping$edition[i] & default == TRUE,
                       .(step, command, repeat_rule)]
  expected <- printed[proposal == transcript, .(step, command, repeat_rule)]
  if (label != "closeout") {
    stopifnot(identical(calls$step, expected$step))
    compare_tables(paste0("29pr04_", label), calls, expected, "step")
  } else {
    # The closest surviving driver postdates closeout by about eight
    # minutes. Identify semantic additions separately from renumbering.
    calls[, occurrence := seq_len(.N), by = .(command, repeat_rule)]
    expected[, occurrence := seq_len(.N), by = .(command, repeat_rule)]
    diffs <- merge(expected, calls, by = c("command", "repeat_rule", "occurrence"), all = TRUE,
                   suffixes = c("_transcript", "_script"))
    diffs[, difference := fcase(is.na(step_script), "transcript only",
                              is.na(step_transcript), "script only",
                              step_script != step_transcript, "renumbered", default = "same")]
    print(diffs[, .N, by = difference])
    print(diffs[grepl("only", difference), .(difference, step_transcript, step_script)])
    stopifnot(sum(diffs$difference == "transcript only") == 2L,
              sum(diffs$difference == "script only") == 4L,
              all(grepl("me1_independent[.]R", diffs[difference == "transcript only", command])),
              all(grepl("dba_local[.]sh|k36_profile_counts[.]py|conway_prepare[.]py",
                        diffs[difference == "script only", command])))
    fwrite(diffs[difference != "same"], file.path(where, "closeout_steps.tsv"), sep = "\t", na = "NA")
  }
}
last <- from_script[version == 17L, .(step, command, repeat_rule)]
duplicate <- from_script[version == 16L, .(step, command, repeat_rule)]
compare_tables("29pr04_last_copy", last, duplicate, "step")
sizes <- from_script[, .(listed = sum(default), optional = sum(!default),
                         templates = uniqueN(command), checkpoints = sum(!is.na(repeat_rule))), by = version]
fwrite(sizes, file.path(where, "sizes.tsv"), sep = "\t")
print(sizes)

# 3. Verify alternate ESC endpoints against the exact run order. The
# two-each EV decomposition became conditional at edition 15.
esc <- record(where, "esc_options.tsv.gz")
ends <- new("populations/esc_endpoints.tsv")
print(ends[, .(planned, last, mapped, missing, paired_tri)])
stops <- esc[phase == "conway_reads" & !is.na(repeat_rule)]
stopifnot(nrow(stops) == 88L, all(stops[coverage == 61, repeat_rule] == "Repeat until finished"))
stops[ends, on = c(coverage = "planned"), accession := i.last]
stopifnot(all(stops[coverage < 61, repeat_rule == paste("Repeat through", accession)]))
declaration <- esc[phase == "conway_test", .(steps = .N,
                   joint = any(grepl("conway_ev_compare[.]R", command))), by = .(version, coverage)]
stopifnot(all(declaration[, joint == (version >= 14L & coverage <= 14L & (version == 14L | coverage == 14L))]))
sim <- new("populations/joint_guard.tsv")
compare_tables("29pr04_joint_guard", sim[, .(version, planned, requested)],
               declaration[version %in% 14:15 & coverage <= 14,
                           .(version, planned = coverage, requested = joint)], c("version", "planned"))
stopifnot(sum(sim$would_stop) == 1L, sim[would_stop == TRUE, planned] == 13L)
fwrite(declaration, file.path(where, "ev_options.tsv"), sep = "\t")

# Check the historical roster for every branch, including the unpaired
# thirteenth sample in the earlier design.
profiles <- new("populations/paired_reference.tsv")
ids <- old("mask_subset_sources.tsv")
stopifnot(identical(profiles[completed == TRUE, run], ids$run),
          identical(profiles[age_analysis == TRUE, run], ids[complete_pairs == TRUE, run]))
sh <- new("populations/depletion.tsv")
verified <- old("depletion_subset_full_verification.tsv")
stopifnot(setequal(sh[reference == "full" & retained == TRUE, accession], verified$accession),
          sum(sh$aligned_on_both) == 6L)
cat(nrow(from_script), "phase calls,", nrow(esc), "optional ESC calls. No archival stage was launched.\n")
