# From research/R in mariner_env run   Rscript verification/rna/check_63f2.R
# Check the missing-file branch and what the old driver actually queried.
# No archived launch command, process or alignment is run.
study <- "../reviews/opus_audit/genotype_sweep_chromatin"
driver <- readLines(file.path(study,"run_fastq_prefilter.sh"))
screen <- readLines(file.path(study,"fastq_prefilter.sh"))
watcher <- readLines(file.path(study,"watch_realign.sh"))
stopifnot(any(grepl('|| echo "$(date -u) FAILED $lib exit $?"',driver,fixed = TRUE)),
          any(grepl('echo "missing $f" >&2; exit 2',screen,fixed = TRUE)),
          any(grepl("grep -oP ' done ",watcher,fixed = TRUE)))
records <- read.delim("63_chromatin_identity/historical/fastq_exit_codes.tsv",na.strings = c("NA",""))
current <- read.delim(file.path(study,"fastq_counts.tsv"))
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/opus/fastq_260812_bap1_locus")
paths <- file.path(retained,records$library,"mini.sam")
sizes <- vapply(paths,function(file) {
  if (!file.exists(file)) return(NA_integer_)
  sum(!startsWith(readLines(file),"@"))
},integer(1))
stopifnot(nrow(records) == 12L,sum(records$observed) == 3L,
          setequal(current$library,records$library[records$observed]),
          identical(unname(sizes),records$sam_records),
          all(records$printed_failure_code[!records$observed] == 0L),
          all(records$corrected_failure_code[!records$observed] == 2L))
print(records[c("library","sam_records","printed_failure_code","corrected_failure_code","observed")])
cat("Three original count rows and",sum(sizes,na.rm = TRUE),"selected SAM records retained.\n")
