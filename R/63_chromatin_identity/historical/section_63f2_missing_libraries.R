# 63_chromatin_identity/historical/section_63f2_missing_libraries.R
# Were the nine 260812 libraries marked FAILED but exit 0 ever scored?
# Unit    One requested chromatin library, two lanes and two mates
# Inputs  63f screen, 63g counts and the preserved FASTQ prefilter log
# Outputs 63_chromatin_identity/historical/fastq_exit_codes.tsv
# Historical check. From research/R in mariner_env run
# Rscript 63_chromatin_identity/historical/section_63f2_missing_libraries.R

study <- "../reviews/opus_audit/genotype_sweep_chromatin"
out <- "63_chromatin_identity/historical"
jobs <- read.delim("63_chromatin_identity/tables/screen.tsv")
measurements <- read.delim("63_chromatin_identity/tables/fastq_counts.tsv")
events <- readLines(file.path(study,"fastq_prefilter.log"))

# 1. Distinguish a missing file from an observed zero in a sequenced sample.
# Each failure follows a line giving the first missing FASTQ. The upstream
# prefilter exits with status 2 when any of its four input files is missing.
failed <- grep(" FAILED ",events)
missing <- events[failed-1L]
stopifnot(all(startsWith(missing,"missing ")))
unavailable <- data.frame(
  library = sub(".* FAILED ([^ ]+) exit .*","\\1",events[failed]),
  missing_file = sub("^missing ","",missing),
  printed_code = as.integer(sub(".* exit ","",events[failed])))
print(unavailable[1, ])
done <- grep(" done .* records$",events,value = TRUE)
completed <- data.frame(library = sub(".* done ([^ ]+) .*","\\1",done),
                        records = as.integer(sub(".* done [^ ]+ ([0-9]+) records","\\1",done)))
stopifnot(!anyDuplicated(c(completed$library,unavailable$library)),
          setequal(c(completed$library,unavailable$library),jobs$library))

# 2. The archived driver looked up the exit code after substituting
# the successful timestamp command. Test that ordering with an isolated
# missing-input status. The repair saves the code before any substitution.
show_status <- function(command) {
  printed <- system2("bash",c("-c",shQuote(command)),stdout = TRUE)
  as.integer(sub(".* exit ","",printed))
}
earlier <- show_status('(exit 2) || echo "$(date -u) FAILED example exit $?"')
repaired <- show_status('(exit 2) || { status=$?; echo "$(date -u) FAILED example exit $status"; }')
cat("Printed after timestamp",earlier,"preserved before timestamp",repaired,"\n")
stopifnot(nrow(unavailable) > 0L,all(unavailable$printed_code == earlier),repaired == 2L)
unavailable$corrected_code <- repaired

# 3. The watcher used the library names that had a completed SAM. It
# never interpreted the misleading exit field as a measured outcome.
trials <- jobs[c("library","supplied_sam","source")]
good <- match(jobs$library,completed$library)
bad <- match(jobs$library,unavailable$library)
first_lane <- sub(";.*","",jobs$path)
trials$sam_records <- completed$records[good]
trials$missing_file <- unavailable$missing_file[bad]
trials$printed_failure_code <- unavailable$printed_code[bad]
trials$corrected_failure_code <- unavailable$corrected_code[bad]
trials$observed <- jobs$library %in% measurements$library
stopifnot(all(first_lane[!is.na(bad)] == trials$missing_file[!is.na(bad)]),
          all(trials$observed == !is.na(good)),all(trials$observed == trials$supplied_sam))
print(table(completed = !is.na(good),measured = trials$observed))
readr::write_tsv(trials,file.path(out,"fastq_exit_codes.tsv"))
cat(sum(!is.na(bad)),"incorrectly printed exit codes,",sum(trials$observed),"observed libraries in",out,"\n")
