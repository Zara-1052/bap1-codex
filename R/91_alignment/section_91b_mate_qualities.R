# 91_alignment/section_91b_mate_qualities.R
# Does a read-1 quality threshold retain the same pairs as a two-mate rule?
# Unit  one primary proper fragment with both mates and a signed TLEN
# Inputs  BAM registry from 91a and all 46 coordinate-sorted lab BAMs
# Outputs  91_alignment/tables/bam/ and BAP1_AUDIT_PAIRS/*.parquet
# Working directory  research/R. Rscript 91_alignment/section_91b_mate_qualities.R

source("91_alignment/paired_reads.R")
out <- "91_alignment/tables/bam"
libraries <- fread("91_alignment/tables/alignments.tsv")
workers <- as.integer(Sys.getenv("AUDIT_BAM_WORKERS","2"))
target <- Sys.getenv("AUDIT_BAM_IDS","")
chunk <- 400000L
fields <- c("qname","flag","rname","mrnm","pos","mpos","isize","mapq","qwidth")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(paired_dir,recursive=TRUE,showWarnings=FALSE)

# 91b.1  Inspect a proper pair before and after grouping -------------------
# Secondary and supplementary flags are removed in read_records(). Build
# the span from |TLEN| and the left end from min(POS,PNEXT) - 1 in R.
path <- libraries[lib=="RING1B_260430_9_ctrl",path]
reader <- Rsamtools::BamFile(path,yieldSize=2000L,index=character())
open(reader)
initial <- read_records(reader,Rsamtools::ScanBamParam(what=fields))
close(reader)
first <- match_records(initial$records)
print(head(initial$records,4L))
print(head(first$pairs,2L))
cat(nrow(first$carry),"records still waiting for a mate at this block boundary\n")

# 91b.2  Keep each observed template before imposing a quality rule --------
# To rerun a single library, set AUDIT_BAM_IDS to its lib value. This
# deliberately recomputes every requested library, including any existing
# result. The second set of P12 marks supports the upstream audit in 92.
if (nzchar(target)) {
    ids <- strsplit(target,",",fixed=TRUE)[[1]]
    stopifnot(all(ids %in% libraries$lib),!anyDuplicated(ids))
    libraries <- libraries[match(ids,lib)]
}
print(libraries[,.(libraries=.N,bytes=sum(bytes)),by=mark])
# Separate child processes release the read-name pool after each library.
result <- parallel::mclapply(seq_len(nrow(libraries)),function(i) {
    cat(format(Sys.time()),"reading",libraries$lib[i],"\n")
    decode_library(libraries[i],fields,chunk,out)
},mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(result,is.data.frame,TRUE)
if (any(failed)) {print(libraries[failed]);print(result[[which(failed)[1]]]);stop("Mate extraction failed")}
totals <- rbindlist(result)
print(totals[,.(lib,pairs,unmapped,q15_primary,q15_proper,all_r1_positive)])
cat("Saved",nrow(totals),"pair tables under",paired_dir,"and QC under",out,"\n")
