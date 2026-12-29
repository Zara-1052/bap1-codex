# 66_noncg/section_66a1b_pilot_WGBS.R
# How many reads and cytosine observations support each pilot WGBS estimate?
# Unit  one adult mouse, two input mates, one deduplicated library
# Inputs  raw FastQC distributions, trimming, Bismark alignment,
#         deduplication and splitting logs and Qualimap summaries on EC2
# Outputs  66_noncg/tables/pilot_quality/wgbs_{reads,quality,contexts,
#          insert_sizes,sources}.tsv and the insert histograms
# Working directory  research/R
# Rscript 66_noncg/section_66a1b_pilot_WGBS.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS","/data2/codex/repos")
folder <- file.path(repos,"mariner_hi-c/biomodal/qc-compare/wgbs")
out <- "66_noncg/tables/pilot_quality"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
samples <- fread("01_measurements/tables/wgbs_samples.tsv")$sample_id
mates <- 1:2
contexts <- c("CpG","CHG","CHH")

# 66a1b.1  Start before trimming, counting both mates ----------------------
# FastQC bins each read by its mean quality. Pool the two histograms
# before dividing. The EM-seq base-quality calculation in 66a1c uses a
# different denominator and cannot be interpreted as this same percentage.
number_after <- function(lines, pattern) {
    line <- grep(pattern,lines,value=TRUE)
    if (length(line)!=1L) {print(line);stop("Expected one line for ",pattern)}
    record <- sub(pattern,"",line)
    digits <- sub("^[^0-9]*([0-9,]+).*","\\1",record)
    value <- as.numeric(gsub(",","",digits,fixed=TRUE))
    stopifnot(is.finite(value))
    value
}
read_quality <- function(path) {
    contents <- unzip(path,list=TRUE)
    entry <- grep("/fastqc_data[.]txt$",contents$Name,value=TRUE)
    stopifnot(length(entry)==1L)
    f <- unz(path,entry,open="rb")
    on.exit(close(f))
    n <- contents$Length[match(entry,contents$Name)]
    bytes <- readBin(f,"raw",n=n)
    stopifnot(length(bytes)==n)
    lines <- strsplit(rawToChar(bytes),"\n",fixed=TRUE)[[1]]
    start <- grep("^>>Per sequence quality scores",lines)
    end <- which(startsWith(lines,">>END_MODULE"))
    end <- min(end[end>start])
    stopifnot(length(start)==1L,lines[start+1L]=="#Quality\tCount")
    values <- fread(text=paste(lines[(start+2L):(end-1L)],collapse="\n"),
                    header=FALSE,col.names=c("score","reads"))
    stopifnot(sum(values$reads)==number_after(lines,"^Total Sequences"))
    values
}
quality <- sources <- list()
for (sample in samples) for (mate in mates) {
    prefix <- paste0("Bap1_Math1_",sample,"_",mate)
    report <- file.path(folder,"trimgalore/logs",paste0(prefix,".fastq.gz_trimming_report.txt"))
    archive <- file.path(folder,"fastqc/zips",paste0(prefix,"_fastqc.zip"))
    counts <- read_quality(archive)
    initial <- number_after(readLines(report),"^Total reads processed:")
    stopifnot(sum(counts$reads)==initial)
    id <- paste(sample,mate)
    quality[[id]] <- cbind(data.table(sample,mate),counts)
    sources[[id]] <- c(report,archive)
}
histograms <- rbindlist(quality)
yield <- histograms[,.(reads=sum(reads),q20=sum(reads[score>=20]),q30=sum(reads[score>=30])),by=.(sample,mate)]
print(yield)
write_precise(histograms,file.path(out,"wgbs_quality.tsv"))

# 66a1b.2  Distinguish aligned from retained pairs -------------------------
# In mouse 3391 a unique alignment record failed sequence extraction.
# Test the count before deduplication against the recorded loss rather
# than treating the one-pair difference as a duplicate.
reads <- methyl <- inserts <- shapes <- list()
for (id in samples) {
    stem <- paste0("Bap1_Math1_",id)
    trimmed <- file.path(folder,"trimgalore/logs",paste0(stem,"_2.fastq.gz_trimming_report.txt"))
    name <- paste0(stem,"_1_val_1_bismark_bt2")
    paths <- c(mapping=file.path(folder,"bismark/alignments/logs",paste0(name,"_PE_report.txt")),
        duplicates=file.path(folder,"bismark/deduplicated/logs",paste0(name,"_pe.deduplication_report.txt")),
        splitting=file.path(folder,"bismark/methylation_calls/splitting_report",
                 paste0(name,"_pe.deduplicated_splitting_report.txt")),
        genome=file.path(folder,"bismark/qualimap/bamqc",stem,"genome_results.txt"),
        histogram=file.path(folder,"bismark/qualimap/bamqc",stem,"raw_data_qualimapReport/insert_size_histogram.txt"))
    sources[[id]] <- unname(paths)
    raw <- yield[sample==id]
    stopifnot(nrow(raw)==2L,raw$reads[1]==raw$reads[2])
    pairs <- raw$reads[1]
    too_short <- number_after(readLines(trimmed),"^Number of sequence pairs removed because .*:")
    report <- readLines(paths["mapping"])
    aligned <- number_after(report,"^Sequence pairs analysed in total:")
    mapped <- number_after(report,"^Number of paired-end alignments with a unique best hit:")
    discarded <- number_after(report,"^Sequence pairs which were discarded because genomic sequence could not be extracted:")
    failed <- number_after(report,"^Sequence pairs with no alignments under any condition:")
    multiple <- number_after(report,"^Sequence pairs did not map uniquely:")
    duplicate_report <- readLines(paths["duplicates"])
    examined <- number_after(duplicate_report,"^Total number of alignments analysed in .*:")
    duplicates <- number_after(duplicate_report,"^Total number duplicated alignments removed:")
    unique_pairs <- number_after(duplicate_report,"^Total count of deduplicated leftover sequences:")
    stopifnot(aligned==pairs-too_short,mapped+failed+multiple==aligned,
              examined==mapped-discarded,unique_pairs==examined-duplicates)
    genome <- readLines(paths["genome"])
    bases <- number_after(genome,"^ +number of mapped bases =")
    genome_size <- number_after(genome,"^ +number of bases =")
    stopifnot(number_after(genome,"^ +number of mapped reads =")==2*unique_pairs)
    reads[[id]] <- data.table(sample=id,method="WGBS",raw_pairs=pairs,raw_reads=2*pairs,
        q20_pct=100*sum(raw$q20)/(2*pairs),q30_pct=100*sum(raw$q30)/(2*pairs),too_short,
        trimmed_input_pairs=aligned,mapped,discarded,examined,duplicates,unique_pairs,
        mapping_pct=100*mapped/aligned,duplication_pct=100*duplicates/examined,
        retained_pct=100*unique_pairs/pairs,mapped_bases=bases,reference_bases=genome_size,
        coverage=bases/genome_size)

    # 66a1b.3  Add modified and unmodified calls across CHG and CHH --------
    # The extractor trimmed two bases at each end of read 2. Keep the
    # pre-combination context totals to show which one dominates.
    split <- readLines(paths["splitting"])
    stopifnot(all(c("Ignoring first 2 bp of Read 2","Ignoring last 2 bp of Read 2") %in% split),
        number_after(split,"^Total number of methylation call strings processed:")==2*unique_pairs)
    modified <- vapply(contexts,function(k) number_after(split,paste0("^Total methylated C's in ",k," context:")),0)
    unmethylated <- vapply(contexts,function(k) number_after(split,paste0("^Total C to T conversions in ",k," context:")),0)
    stopifnot(sum(modified+unmethylated)==number_after(split,"^Total number of C's analysed:"))
    tab <- data.table(context=contexts,modified,unmethylated)
    tab <- rbind(tab,tab[context!="CpG",.(context="CH",modified=sum(modified),unmethylated=sum(unmethylated))])
    tab[, pct:=100*modified/(modified+unmethylated)]
    methyl[[id]] <- cbind(data.table(sample=id,method="WGBS"),tab)

    # 66a1b.4  Can the displayed insert histogram recover the full median?
    # The grid can end before the largest possible insert. Compute the
    # middle two positions on that support and keep the full-report value.
    sizes <- fread(paths["histogram"],skip=1L,header=FALSE,col.names=c("bp","pairs"))
    stopifnot(all(diff(sizes$bp)>0),sum(sizes$pairs)<=unique_pairs)
    sizes[, cumulative:=cumsum(pairs)]
    represented <- sum(sizes$pairs)
    middle <- (represented+1)/2
    ordered <- c(floor(middle),ceiling(middle))
    histogram_bp <- mean(sizes$bp[findInterval(ordered-1,sizes$cumulative)+1L])
    full_bp <- number_after(genome,"^ +median insert size =")
    # Treating all unshown pairs as longer than the histogram permits
    # an independent reconstruction from the cumulative count.
    whole <- c(floor((unique_pairs+1)/2),ceiling((unique_pairs+1)/2))
    extended_bp <- mean(sizes$bp[findInterval(whole-1,sizes$cumulative)+1L])
    inserts[[id]] <- data.table(sample=id,method="WGBS",unique_pairs,
        displayed_pairs=represented,not_shown=unique_pairs-represented,
        max_shown_bp=max(sizes$bp),histogram_bp,extended_bp,full_bp)
    shapes[[id]] <- cbind(data.table(sample=id),sizes)
}
reads <- rbindlist(reads)
context <- rbindlist(methyl)
insert <- rbindlist(inserts)
print(reads[,.(sample,raw_reads,mapping_pct,duplication_pct,unique_pairs,retained_pct,coverage)])
print(context[context=="CH"])
print(insert)
write_precise(reads,file.path(out,"wgbs_reads.tsv"))
write_precise(context,file.path(out,"wgbs_contexts.tsv"))
write_precise(insert,file.path(out,"wgbs_insert_sizes.tsv"))
write_precise(rbindlist(shapes),file.path(out,"wgbs_insert_histograms.tsv"))
paths <- sort(unique(unlist(sources)),method="radix")
write_precise(data.table(path=paths,sha256=vapply(paths,function(p) digest::digest(file=p,algo="sha256"),"")),
              file.path(out,"wgbs_sources.tsv"))
cat("Saved both WGBS input reads, cytosine counts and insert-size denominators in",out,"\n")
