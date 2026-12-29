# 92_provenance/section_92q5_cre_mates.R
# Could a text comparison of the alignment score conceal the Cre signal?
# Unit  mate and distinct read pair among the first two million spots
# Inputs  20a metadata, X03453.1 FASTA, local FASTQs or retained SAMs when available
#         and the archived aggregate counts from the earlier two attempts
# Outputs  92_provenance/tables/markers/cre_*.tsv documenting the inputs and
#          separate supplied aggregates and fresh counts when possible
# Working directory  research/R. Rscript 92_provenance/section_92q5_cre_mates.R
# The present copy has no individual reads from this particular subset.
# No transfer is performed by this script.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
old <- "../reviews/opus_audit/provenance/verify"
out <- "92_provenance/tables/markers"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bin <- "/data2/codex/work/environments/mariner_env/bin"
reference <- "/data2/codex/work/retained/noncg/src/X03453.1.fa"
# Optional local source directory. Full original FASTQs retain their
# submitted filenames. The historical two-million-record slices instead
# use fq/<library>_R1.fastq and R2. Individual verifier SAMs are optional.
input <- Sys.getenv("BAP1_CRE_FASTQ","")
meta <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
desired <- c("H3K27me3LateCtrl2","H3K27me3LateCtrl1","H3K27me3LateCtrl4","H3K27me3LateMut2")
limit <- 2000000L
work <- tempfile("cre_subset_")
dir.create(work)
idx <- file.path(work,"cre")

# 92q5.1  Keep the specific original subset and target --------------------
# Prepare the local reference even if the read subset was removed.
# Bowtie2 --upto uses a prefix. It cannot recreate this test from a
# random subsample, a different control, or a fragment-position archive.
# The retained ENA copy used by 90h has the same bases. Reproduce the
# earlier FASTA name and 70-column wrapping used in the index and
# preserve a small accession file beside the counts.
fasta <- readLines(reference)
stopifnot(startsWith(fasta[1],">ENA|X03453|X03453.1 "))
title <- sub(">ENA|X03453|",">",fasta[1],fixed=TRUE)
bases <- paste(fasta[-1L],collapse="")
starts <- seq.int(1L,nchar(bases),70L)
target <- c(title,substring(bases,starts,starts+69L))
writeLines(target,paste0(idx,".fa"))
writeLines(target,file.path(out,"cre_reference.fa"))
md5 <- unname(tools::md5sum(paste0(idx,".fa")))
print(md5)
stopifnot(system2(file.path(bin,"bowtie2-build"),shQuote(c("-q",paste0(idx,".fa"),idx)))==0)
samples <- meta[match(desired,public_name),.(library=public_name,srr=run_accession,date=collection_date,
            filename1,filename2,spots)]
inputs <- melt(samples,id.vars=c("library","srr","date","spots"),
       measure.vars=c("filename1","filename2"),value.name="name")
inputs[,mate:=ifelse(variable=="filename1",1L,2L)]
inputs[,`:=`(local=NA_character_,sam=NA_character_)]
if(nzchar(input)) {
    inputs[,local:=file.path(input,"fq",paste0(library,"_R",mate,".fastq"))]
    inputs[!file.exists(local),local:=file.path(input,name)]
    inputs[,sam:=file.path(input,paste0(library,"_R",mate,".cre.sam"))]
    # Verify the submitted byte stream if using a complete mate file.
    for(i in which(file.exists(inputs$local) & basename(inputs$local)==inputs$name)) {
        row <- inputs[i]
        source <- meta[run_accession==row$srr]
        stopifnot(nrow(source)==1L,
           unname(tools::md5sum(row$local))==source[[paste0("md5",row$mate)]])
    }
}
inputs[,`:=`(reads_present=file.exists(local),alignments_present=file.exists(sam),reference_md5=md5)]
print(inputs[,.(library,srr,mate,reads_present,alignments_present)])
write_precise(inputs,file.path(out,"cre_inputs.tsv"))

# 92q5.2  Require numeric AS ≥80 and at least 50 aligned M bases ----------
# awk substr() yielded a string. For example, "193" compares below
# "80" lexically even though it exceeds 80 as an integer. Show both
# versions for the score range, without treating it as observed reads.
rules <- data.table(score=0:310)
rules[,`:=`(text=as.character(score)>="80",numeric=score>=80L)]
print(rules[score %in% c(79L,80L,99L,100L,193L)])
write_precise(rules,file.path(out,"cre_score_rule.tsv"))
count_mates <- function(file) {
    lines <- strsplit(readLines(file),"\t",fixed=TRUE)
    if (!length(lines)) return(data.table(pair=character(),pos=integer(),score=integer(),
                    M=integer(),initial=logical(),corrected=logical()))
    x <- rbindlist(lapply(lines,function(fields) {
        tag <- grep("^AS:i:",fields,value=TRUE)
        as_text <- if (length(tag)) sub("^AS:i:","",tail(tag,1L)) else "-1"
        matches <- regmatches(fields[6],gregexpr("[0-9]+M",fields[6]))[[1L]]
        aligned <- sum(as.integer(sub("M$","",matches)))
        data.table(pair=sub("/[12]$","",fields[1L]),pos=as.integer(fields[4]),
           score=as.integer(as_text),M=aligned,initial=as_text>="80" & aligned>=50L,
           corrected=as.integer(as_text)>=80L & aligned>=50L)
    }))
    x
}
results <- list()
for (i in seq_len(nrow(inputs))) {
    info <- inputs[i]
    sam <- info$sam
    if (!info$alignments_present && info$reads_present) {
        sam <- file.path(work,paste0(info$library,"_R",info$mate,".sam"))
        args <- c("--local","-p","4","--no-unal","--no-hd","--upto",as.character(limit),
                  "-x",idx,"-U",info$local,"-S",sam)
        log <- file.path(work,paste0(i,".log"))
        stopifnot(system2(file.path(bin,"bowtie2"),shQuote(args),stderr=log)==0)
        count <- grep("^[0-9]+ reads;",readLines(log),value=TRUE)
        stopifnot(as.integer(sub(" .*","",count))==limit)
    }
    if (!file.exists(sam)) next
    x <- count_mates(sam)
    x[,`:=`(library=info$library,mate=info$mate)]
    results[[paste(info$library,info$mate)]] <- x
}
if (length(results)) {
    rows <- rbindlist(results)
    keep <- melt(rows,id.vars=c("library","mate","pair","pos","score","M"),
               measure.vars=c("initial","corrected"),variable.name="rule",value.name="pass")[pass==TRUE]
    # A library with zero alignments can still have two complete mates.
    # A missing file cannot support either a zero count or a pair union.
    by_rule <- keep[,.(R1=uniqueN(pair[mate==1L]),R2=uniqueN(pair[mate==2L]),
              either=uniqueN(pair),mean_score=mean(score)),by=.(library,rule)]
    observed <- CJ(library=desired,rule=c("initial","corrected"))
    observed[, `:=`(mate1=paste(library,1L) %in% names(results),
                   mate2=paste(library,2L) %in% names(results))]
    observed <- merge(observed,by_rule,by=c("library","rule"),all.x=TRUE)
    observed[mate1 & is.na(R1),R1:=0L]
    observed[mate2 & is.na(R2),R2:=0L]
    observed[mate1 & mate2 & is.na(either),either:=0L]
    observed[mate1==FALSE,R1:=NA_integer_]
    observed[mate2==FALSE,R2:=NA_integer_]
    observed[!mate1 | !mate2,either:=NA_integer_]
    by_window <- keep[rule=="corrected",.N,by=.(library,position200=pos%/%200L*200L)]
    write_precise(observed,file.path(out,"cre_observed.tsv"))
    write_precise(by_window,file.path(out,"cre_observed_positions.tsv"))
    write_precise(rows,file.path(out,"cre_observed_mates.tsv.gz"))
}

# 92q5.3  What can still be checked without reading the original mates? ----
# Inclusion–exclusion recovers the number positive in both mates from
# the retained counts. The same table does not identify their query IDs.
load_record <- function(name) fread(file.path(old,"results",name),colClasses=list(character="date"))
bad <- load_record("v5_cre_counts_attempt1_INVALID_awk_string_bug.tsv")
good <- load_record("v5_cre_counts.tsv")
record <- rbindlist(list(text=bad,numeric=good),idcol="version")
record[,both:=cre_mates_R1+cre_mates_R2-cre_pairs_either_mate]
record[,`:=`(only_R1=cre_mates_R1-both,only_R2=cre_mates_R2-both,
                positive_per_million=cre_pairs_either_mate*1e6/records_R1)]
stopifnot(all(record$both>=0L),all(record$date==samples$date[match(record$library,samples$library)]))
print(record)
write_precise(record,file.path(out,"cre_supplied.tsv"))
cat("Reprocessed",length(results),"of",nrow(inputs),"mate files. Supplied counts are separate.\n")
