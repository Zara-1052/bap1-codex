# 91_alignment/section_91k2_markdup.R
# Does a mate-aware duplicate caller recover the same low library complexity?
# Unit  one 260810 RING1B library before and after samtools markdup
# Inputs  the laboratory three-pair sheet and original coordinate-sorted BAMs
# Outputs  91_alignment/tables/markdup/ and replacement BAMs in AUDIT_DEDUP_DIR
# Working directory  research/R. Rscript 91_alignment/section_91k2_markdup.R
# EC2. A separate writable temporary directory is needed for each sort.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
sheet <- fread("/data2/rs_256/workdir/DPA/samplesheets/Ring1B_instance_3rep.csv")
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"
out <- "91_alignment/tables/markdup"
replacements <- Sys.getenv("AUDIT_DEDUP_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"ring_dedup"))
only <- Sys.getenv("AUDIT_DEDUP_IDS","")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(replacements,recursive=TRUE,showWarnings=FALSE)
stopifnot(all(file.exists(sheet$bamReads)),!anyDuplicated(sheet$SampleID))
system2(sam,"--version")

# 91k2.1  Remove duplicates using paired alignment information --------------
# Collate to put mates together, fixmate -m to attach mate scores, then
# coordinate-sort before duplicate removal. Use the same filenames in a
# separate directory so the sample sheet can be matched without edits.
remove_duplicates <- function(row) {
    file <- basename(row$bamReads)
    destination <- file.path(replacements,file)
    if (normalizePath(row$bamReads)==normalizePath(destination,mustWork=FALSE) ||
        file.exists(destination)) stop("Use a fresh replacement directory for ",file)
    temporary <- tempfile(pattern="ring_sort_")
    dir.create(temporary)
    prefix <- function(tag) shQuote(file.path(temporary,tag))
    stats <- file.path(out,sub("[.]bam$",".markdup_stats.txt",file))
    # Compress the sorted stream before passing it on. This changes
    # transfer size only. The alignments, sort key and caller are unchanged.
    command <- paste(
        sam,"collate -O -u -T",prefix("collate"),shQuote(row$bamReads),
        "|",sam,"fixmate -m -u - -",
        "|",sam,"sort -l 1 -m 1500M -T",prefix("sort"),"-",
        "|",sam,"markdup -r -s -f",shQuote(stats),"-T",prefix("mark"),"-",shQuote(destination))
    cat(format(Sys.time()),command,"\n")
    status <- system2("bash",c("-o","pipefail","-c",shQuote(command)))
    if (status!=0L) stop(file," failed with exit ",status)
    stopifnot(system2(sam,c("quickcheck",shQuote(destination)))==0L,
              system2(sam,c("index",shQuote(destination)))==0L)
    totals <- readLines(stats)
    value <- function(key) as.numeric(sub(".*: ","",totals[startsWith(totals,paste0(key,": "))]))
    records <- function(f) as.numeric(system2(sam,c("view","-c","-F","2304",shQuote(f)),stdout=TRUE))
    before <- records(row$bamReads)
    after <- records(destination)
    data.table(library=row$SampleID,file,before,after,fraction_removed=1-after/before,
           read=value("READ"),written=value("WRITTEN"),duplicate=value("DUPLICATE PAIR"),
           estimated=value("ESTIMATED_LIBRARY_SIZE"),sha256=digest::digest(file=destination,algo="sha256"))
}

# 91k2.2  Run serially to limit simultaneous sort files ---------------------
# For a desired subset choose IDs such as ctrl1,mut1. The original three
# batches were pairs 1, 2 and 3. All used identical alignment rules.
if (nzchar(only)) {
    ids <- strsplit(only,",",fixed=TRUE)[[1]]
    stopifnot(all(ids %in% sheet$SampleID))
    sheet <- sheet[match(ids,SampleID)]
}
for (i in seq_len(nrow(sheet))) {
    result <- remove_duplicates(sheet[i])
    stopifnot(result$read==result$before,result$written==result$after,
              result$before-result$after==result$duplicate)
    print(result)
    write_precise(result,file.path(out,paste0(result$library,".tsv")))
}
cat("Saved mate-aware duplicate results for",nrow(sheet),"libraries in",out,"\n")
