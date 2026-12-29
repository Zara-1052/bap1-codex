# Rscript verification/core/conditional_paths.R
# Check every absent local filename resolved by file_calls.R. A default
# filename in an unrequested or guarded branch need not have a result.
# Run in research/R after the study outputs and file_calls.R.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
calls <- fread("verification/core/file_calls.tsv.gz")
missing <- calls[nzchar(path) & available==FALSE]
stopifnot(nrow(missing)>0,!any(file.exists(missing$path)))
map <- list(
    "15_cell_identity"=c("conditional reader","Original Kozareva tar file absent. Use the preserved aggregate unless RNA_KOZAREVA_ARCHIVE is supplied."),
    "16_external_rna"=c("planned study","The TRAP arm has no corresponding historical fits. Only the deferred manifest is available."),
    "28_spike"=c("raw input absent","Restored prefixes require the original FASTQs. Only selected candidate pairs remain."),
    "29_normal_reference"=c("raw input absent","No new FASTQ prefix. The original calibration panel used the ten logged prefix totals."),
    "59_cerebellar_dnmt"=c("raw input absent","No independent four-run call-level intervals without the alignments. The supplied estimates and filter totals are retained."),
    "61_state_mixture"=c("no positive rows","All sixteen outer tests compatible. No positive certificate to export."),
    "67_snp_blocks"=c("raw input absent","The complete strain panel and per-library allele catalogs are missing. Earlier tables and aggregate comparisons have separate paths."),
    "69_strand_index"=c("raw input absent","Only run on a complete matching local SRA archive. The decoder comparison is conditional."),
    "80_discordance"=c("separate rerun","The native ridge branch preserves the first run and writes elsewhere on request. See the staged native replay comparison."),
    "92_provenance"=c("raw input absent","No Cre-screen FASTQ subsets or SAMs for independent alignment. The separate saved counts support summary checks."))
missing[,chapter:=sub("/.*$","",script)]
problem <- missing[!chapter %in% names(map)]
if(nrow(problem)) {print(problem); stop("Review an additional path")}
missing[,reason:=vapply(chapter,function(x) map[[x]][1],"")]
missing[,limit:=vapply(chapter,function(x) map[[x]][2],"")]
missing[,guide:=file.path(chapter,"README.md")]
stopifnot(all(file.exists(missing$guide)))
missing[grepl("/gap_counts[.]tsv$",path),limit:=
    "Only written for the full VCF panel. With screen=candidates this branch is skipped, and full would also change the output directory."]
# Check the two known alternatives used in place of a missing raw input.
stopifnot(file.exists("15_cell_identity/inputs/atlas_aggregate.rds"))
conditional <- fread("61_state_mixture/tables/distant.tsv")
stopifnot(nrow(conditional)==16L,all(conditional$compatible_outer))
native <- missing[chapter=="80_discordance"]
stopifnot(nrow(native)==4L,all(file.exists(sub("/rerun/","/",native$path))))
fwrite(missing[,.(script,line,role,path,reason,limit,guide)],"verification/core/conditional_paths.tsv",sep="\t",quote=TRUE)
print(missing[, .N,by=.(role,reason)])
print(missing[role=="read",.(script,line,path)])
cat(nrow(missing),"resolved call locations without a file at the default path\n")
