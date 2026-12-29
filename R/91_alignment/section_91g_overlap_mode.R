# 91_alignment/section_91g_overlap_mode.R
# Which mapping-quality threshold and counting unit recover the lab columns?
# Unit  normalized magnitude and raw overlaps at a fixed consensus site
# Inputs  lab count files in 91a and four original BAMs
# Outputs  91_alignment/tables/overlap/ including raw counts and effective sizes
# Working directory  research/R. Rscript 91_alignment/section_91g_overlap_mode.R
# Use R from the laboratory diffbind environment. All recounts are serial.

suppressPackageStartupMessages({
    library(GenomicAlignments)
    library(Rsamtools)
    library(BiocParallel)
    library(data.table)
})
setDTthreads(1L)
register(SerialParam())
source("shared/precision.R")
input <- "91_alignment/tables"
folder <- file.path(input,"overlap")
runs <- fread(file.path(input,"runs.tsv"))
models <- fread(file.path(input,"model_columns.tsv"),colClasses="character")
libraries <- fread(file.path(input,"libraries.tsv"),colClasses="character")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# 91g.1  Test the two neighboring adult samples before extending to histones
# Count matched pairs on GST. The other alternative treats each mate as a
# read. The reported size is filtered records divided by two for pairs.
gst <- data.table(run="mecp2_adult",column=c(rep("S47ctrl1",3),"S48mut1"),
                  single=FALSE,threshold=c(0L,15L,30L,15L))
p12 <- data.table(run="p12ub_250823",column="mut4",single=c(TRUE,TRUE,TRUE,FALSE),
                  threshold=c(0L,15L,30L,15L))
ring <- data.table(run="ring1b_3rep",column="mut3",single=TRUE,threshold=15L)
plan <- rbind(gst,p12,ring)
plan[models,on=.(run,column),lib:=i.lib]
plan[libraries,on="lib",path:=i.path]
plan[,test:=paste(column,ifelse(single,"reads","pairs"),threshold,sep="_")]
stopifnot(all(file.exists(plan$path)),!anyDuplicated(plan$test))
print(plan[,.(test,run,lib)])
focus <- Sys.getenv("AUDIT_OVERLAP_TESTS","")
if (nzchar(focus)) {
    chosen <- strsplit(focus,",",fixed=TRUE)[[1]]
    stopifnot(all(chosen %in% plan$test))
    plan <- plan[match(chosen,test)]
}

# 91g.2  Require an unambiguous overlap at the retained assembly coordinates
# Passing MAPQ is a read filter. Whole supplementary alignments and the
# duplicate flag keep package defaults. Never modify a lab BAM.
probe <- function(row) {
    id <- row$run
    table <- read.csv(paste0(runs[run==id,stem],"_normalized_counts.csv"),check.names=FALSE)
    regions <- GRanges(table$seqnames,IRanges(table$start,table$end))
    # The paired-end diagnostic reads from the handle. Give each pass
    # its own reader so that site counting starts at the first record.
    paired <- suppressMessages(testPairedEndBam(BamFile(row$path)))
    param <- ScanBamParam(flag=scanBamFlag(isDuplicate=NA),mapqFilter=row$threshold)
    files <- BamFileList(BamFile(row$path),yieldSize=5000000L)
    counts <- as.numeric(assay(summarizeOverlaps(features=regions,reads=files,
           singleEnd=row$single,ignore.strand=TRUE,mode="IntersectionNotEmpty",
           inter.feature=TRUE,fragments=FALSE,param=param)))
    records <- countBam(BamFile(row$path),param=param)$records
    stopifnot(records>0)
    size <- if (row$single) records else records/2
    old <- table[[row$column]]
    raw <- data.table(site=seq_along(counts)-1L,chrom=table$seqnames,
                      start=table$start,end=table$end,n=counts,normalized=old)
    use <- counts>0
    ratios <- old[use]/counts[use]
    center <- median(ratios)
    raw[,ratio:=fifelse(n>0,normalized/n,NA_real_)]
    raw[,constant:=fifelse(n>0,abs(ratio/center-1)<1e-6,normalized==0)]
    failed <- raw[constant==FALSE]
    if (nrow(failed)) print(head(failed,2))
    write_precise(raw,file.path(folder,paste0(row$test,"_counts.tsv.gz")))
    data.table(test=row$test,paired,records,size,displayed_size=round(size),
               sites=length(counts),positive=sum(use),constant_all=sum(raw$constant),
               median=center,cv=sd(ratios)/mean(ratios),constant_fraction=mean(abs(ratios/center-1)<1e-6),
               correlation=cor(old,counts))
}

# 91g.3  Check the counts before fitting any differential model ------------
# If all sites agree up to a constant, a single multiplicative factor is
# sufficient to go between the count and its normalized column.
for (i in seq_len(nrow(plan))) {
    cat(format(Sys.time()),plan$test[i],"\n")
    result <- probe(plan[i])
    print(result)
    write_precise(result,file.path(folder,paste0(result$test,"_summary.tsv")))
    invisible(gc(FALSE))
}
cat("Saved",nrow(plan),"direct overlap tests in",folder,"\n")
