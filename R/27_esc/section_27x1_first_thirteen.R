# 27_esc/section_27x1_first_thirteen.R
# If the stem-cell comparison had stopped at 13 files, which H3K27me3 pair would remain?
# Unit    one complete library, then one genotype pair for each assay
# Inputs  27a, 27d and 27g registrations, fragment receipts and per-run counts
# Outputs 27_esc/tables/thirteen with distinct technical and analytic rosters
# From research/R in mariner_env run
# Rscript 27_esc/section_27x1_first_thirteen.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "27_esc/tables"
out <- file.path(root, "thirteen")
folders <- c("sources", "sampling", "counts")
for (folder in folders) dir.create(file.path(out, folder), recursive = TRUE, showWarnings = FALSE)
roster <- fread(file.path(root, "sources/empty_vector.tsv"), integer64 = "double")
history <- fread(file.path(root, "counts/planned_thirteen.tsv"))
evidence <- fread(file.path(root, "sampling/conway_ev_integrity.tsv"))
regions <- fread(file.path(root, "sampling/conway_ev_ranges.tsv"))
adapters <- fread(file.path(root, "sampling/conway_ev_trim.tsv"))
count_limit <- 13L

# 1. Include the first 13 registered runs, regardless of genotype balance.
# Identify the unpaired sample by mark and replicate from the roster,
# so it remains traceable as a technical observation.
sources <- roster[step < count_limit]
sources[, partners := uniqueN(cell), by = .(mark, rep)]
sources[, paired := partners == 2L]
print(sources[mark == "tri", .(step, gsm, run_accession, cell, rep, paired)])
single <- sources[paired == FALSE]
stopifnot(identical(sources$gsm, history$gsm), identical(sources$paired, history$paired),
          nrow(single) == 1L, single$gsm == "GSM5315895",
          all(sources$input_gsm %in% sources$gsm))

# 2. Technical checks count every measured archive, even the one
# excluded from comparison. The later full experiment also measured
# its mate. Never use that fourteenth archive in this contingency.
checks <- evidence[match(sources$run_accession, run)]
checks[, paired := sources$paired]
ranges <- regions[run %in% checks$run]
strata <- ranges[, .(selected = sum(end - start + 1L)), by = .(run, stratum)]
stopifnot(identical(checks$gsm, sources$gsm), nrow(strata) == 16L * count_limit,
          all(strata$selected == 125000L), all(checks$raw == sources$read_count),
          all(checks$sha256 == history$sha256), all(checks$rows == history$autosomes))
print(checks[, .(raw = sum(raw), selected = sum(selected), after = sum(post_trim),
                 autosomal_fragments = sum(rows)), by = paired])
write_precise(checks, file.path(out, "sampling/conway_ev_integrity.tsv"))
write_precise(ranges, file.path(out, "sampling/conway_ev_ranges.tsv"))
write_precise(history, file.path(out, "counts/conway_ev_available.tsv"))

# 3. Only complete pairs enter calibration, assignment, effects,
# repeat trimming diagnostics and the independent window check.
analysis <- sources[paired == TRUE]
counts <- history[paired == TRUE]
trim <- adapters[match(analysis$gsm, gsm)]
stopifnot(identical(analysis$gsm, counts$gsm), identical(analysis$gsm, trim$gsm),
          sum(analysis$mark == "tri") == 2L, all(analysis$input_gsm %in% analysis$gsm))
print(analysis[, .(profiles = .N, pairs = uniqueN(rep)), by = mark])
write_precise(sources, file.path(out, "sources/all_thirteen.tsv"))
write_precise(analysis[, !c("partners", "paired")], file.path(out, "sources/empty_vector.tsv"))
write_precise(counts, file.path(out, "counts/conway_ev_qc.tsv"))
write_precise(trim, file.path(out, "sampling/conway_ev_trim.tsv"))
cat("Technical and paired rosters saved in", out, "\n")
cat("For this sensitivity run 27i through 27m with BAP1_CONWAY_COVERAGE=13. Stop before 27n.\n")
