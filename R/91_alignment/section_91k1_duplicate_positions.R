# 91_alignment/section_91k1_duplicate_positions.R
# Could strong RING1B peaks alone explain the repeated coordinates?
# Unit  one proper-pair midpoint on chr19 in each 260810 library
# Inputs  laboratory SEACR BEDs and 91b proper pairs
# Outputs  91_alignment/tables/ring_duplicates.tsv and ring_duplicate_groups.tsv.gz
# Working directory  research/R. Rscript 91_alignment/section_91k1_duplicate_positions.R

source("91_alignment/paired_reads.R")
out <- "91_alignment/tables"
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
sheet <- fread(file.path(sheets,"Ring1B_instance_3rep.csv"))
registry <- fread(file.path(out,"alignments.tsv"))
sheet[registry,on=.(bamReads=path),id:=i.lib]
chr <- "chr19"
stopifnot(!anyNA(sheet$id))

# 91k1.1  Compare duplicate fractions inside and outside each library's peaks
# Preserve one record per primary proper pair. A positive TLEN marks its
# leftmost mate. The midpoint at left + floor(span/2) belongs to [start,end).
count <- function(i) {
    bins <- fread(sheet$Peaks[i],header=FALSE,select=1:3,col.names=c("chrom","start","end"))[chrom==chr]
    setorder(bins,start)
    x <- as.data.table(read_parquet(paired_path(sheet$id[i]),c("ch","left","span")))[ch==19L]
    stopifnot(min(x$span)>0L,max(x$span)<10000L)
    mid <- x$left+x$span%/%2L
    j <- findInterval(mid,bins$start)
    inside <- j>0 & mid<bins$end[pmax(j,1L)]
    key <- as.numeric(x$left)*10000+x$span
    duplicate_fraction <- function(k) 1-uniqueN(k)/length(k)
    stats <- data.table(lib=sheet$SampleID[i],condition=sheet$Condition[i],chrom=chr,
                        peaks=nrow(bins),peak_bp=sum(bins$end-bins$start),
                        n_in=sum(inside),dup_in=duplicate_fraction(key[inside]),
                        n_out=sum(!inside),dup_out=duplicate_fraction(key[!inside]),
                        dup_all=duplicate_fraction(key),frip_chrom=mean(inside))
    x[,in_peak:=inside]
    groups <- x[,.(copies=.N),by=.(left,span,in_peak)]
    groups[,lib:=sheet$SampleID[i]]
    list(stats=stats,groups=groups)
}
first <- count(1L)
print(first$stats)
print(first$groups[order(-copies)][1:4])

# 91k1.2  A high fraction outside peaks is evidence against a pure
# saturation explanation. This proxy does not identify PCR duplicates.
counts <- c(list(first),lapply(2:nrow(sheet),count))
summary <- rbindlist(lapply(counts,"[[","stats"))
print(summary)
write_precise(summary,file.path(out,"ring_duplicates.tsv"))
write_precise(rbindlist(lapply(counts,"[[","groups")),file.path(out,"ring_duplicate_groups.tsv.gz"))
cat("Saved duplicate summaries in",out,"\n")
