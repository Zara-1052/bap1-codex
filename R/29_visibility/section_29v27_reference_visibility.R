# 29_visibility/section_29v27_reference_visibility.R
# Are the RNA-poor comparison windows as observable as the expressed gene reference?
# Unit    a 4,000 bp interval centered on a rounded kilo-base boundary
# Inputs  29sp09 common laboratory and public profiles, 29sp11 direct RNA counts, 27f mask runs and core FASTA
# Outputs 29_visibility/tables/ visibility_quiet.tsv.gz, reference_visibility.rds and quiet_integer_counts.tsv.gz
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v27_reference_visibility.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
source("29_visibility/visibility.R")
out <- visibility_root
full <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
regions <- as.data.table(tsv_decimal(file.path(specific_root,"laas_all_regions.tsv.gz")))
active <- readRDS(file.path(specific_root,"public_windows.rds"))
rna <- fread(file.path(specific_root,"quiet_rna_counts.tsv.gz"))

# 29v27.1  Measure runs and both hypothetical mates on the rounded window ----
# The center is the right of the two central bases. The
# neighborhood is 4,000 bp here, unlike the 4,001 bp summit.
d <- regions[quiet | expressed_3]
stopifnot(all(d$end-d$start==4000L),sum(d$quiet)==1477L,sum(d$expressed_3)==124L)
z <- window_visibility(d)
d <- cbind(d,z$score)
write_precise(d,file.path(out,"visibility_quiet.tsv.gz"))
write_precise(cbind(d[,.(landmark,part)],z$raw),file.path(out,"quiet_integer_counts.tsv.gz"))

# 29v27.2  Require no aligned RNA base in the stricter version ----
counts <- rna[,.(reads=sum(any)),by=.(landmark,part)]
i <- counts[d,on=c("landmark","part"),which=TRUE]
stopifnot(!anyNA(i),!anyDuplicated(i))
d[,silent:=counts$reads[i]==0L]
span <- GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end))
sequence <- Rsamtools::scanFa(full,param=span)
stopifnot(!any(Biostrings::letterFrequency(sequence,"N")>0L))
d[,gc:=as.numeric(Biostrings::letterFrequency(sequence,"GC"))/4000]
d[,cgs:=log1p(Biostrings::vcountPattern("CG",sequence,fixed=TRUE))]
d[,c("gc_sq","cgs_sq"):=list(gc^2,cgs^2)]
print(d[both_upper_quartile | expressed_3,.(n=.N,any_RNA=sum(!silent),mean_hidden=mean(fraction)),by=expressed_3])

# 29v27.3  Withhold the control H3K27me3 libraries used to select windows ----
# Public IP and input are the aggregated profiles. Separate
# windows share a library. Preserve every adult library column.
x <- active[d,on=c("landmark","part"),which=TRUE]
stopifnot(!anyNA(x),!anyDuplicated(x),all(active$start[x]==d$start & active$end[x]==d$end),
          identical(active$chrom[x],d$chrom))
tracks <- list()
labels <- c(k36me3="H3K36me3",k36me2="H3K36me2",me3="H3K27me3")
for (label in names(labels)) {
  marker <- labels[[label]]
  for (group in c("ctrl","mut")) {
    raw <- lab_values(active[x],label,group)
    id <- paste(group,marker,"CUT",sep="_")
    stopifnot(max(abs(rowMeans(raw)-d[[id]]))<3e-6)
    if (label=="me3" && group=="ctrl") raw <- raw[,-(1:2)]
    tracks[[id]] <- raw
  }
  for (age in c("P7","P21")) for (assay in c("IP","input")) {
    id <- paste(age,marker,assay,sep="_")
    tracks[[id]] <- matrix(d[[id]],ncol=1L)
  }
}
saveRDS(list(positions=d,tracks=tracks),file.path(out,"reference_visibility.rds"))
cat("Saved",nrow(d),"regions and",length(tracks),"assay panels in",out,"\n")
