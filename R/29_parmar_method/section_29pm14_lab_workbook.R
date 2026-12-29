# 29_parmar_method/section_29pm14_lab_workbook.R
# Can the overlapping tally be detected in a retained laboratory worksheet?
# Unit    one H2A.Z-family measurement for each assayed region and library
# Inputs  April 2026 H2A.Z genotype quantitation text matrix and sorted-region BED
# Outputs side-by-side historical and corrected tallies with sample labels and effects
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm14_lab_workbook.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
folder <- "/data2/rs_256/genomewide_plots/260417_ap_h2az_genotype_quant_upreg"
base <- "260417_ap_h2az_genotype_quant"
text_matrix <- file.path(folder,paste0(base,".tab"))
bed <- file.path(folder,paste0(base,".bed"))
dest <- file.path(out,"workbook")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)

# 29pm14.1  Which group does the first numerical bin belong to? ----
# The initial header field gives the group size. Data rows contain
# only measurements, beginning with the first bin in the first sample.
# Recover sample labels before any reordering by genotype.
headings <- readLines(text_matrix,n=3L)
header <- strsplit(headings[3L],"\t",fixed=TRUE)[[1]]
blocks <- rle(header[-1L])
design <- data.table(order=seq_along(blocks$values),sample=blocks$values,bins=blocks$lengths)
design[,name:=sub("[.].*$","",sample)]
design[,mark:=sub("^sorted_([^_]+)_.*","\\1",name)]
design[,genotype:=sub("^sorted_[^_]+_([^_]+)_.*","\\1",name)]
design[,next_sample:=shift(name,type="lead")]
stopifnot(all(design$bins==2000),!anyDuplicated(design$name))
print(design[,.(profiles=.N),by=.(mark,genotype)])
write_precise(design,file.path(dest,"libraries.tsv"))
coords <- fread(bed,header=TRUE,select=1:3,col.names=c("chrom","start","end"))
coords[,Coordinate:=paste0(chrom,":",start,"-",end)]
stopifnot(as.integer(sub(".*:","",header[1L]))==nrow(coords))
# The laboratory worksheet uses start directly. The S3 worksheet
# uses start+1. Keep their original conventions in separate files.
print(head(coords))

# 29pm14.2  Read every row and stop each sum at its own boundary ----
# The historical tally advances 2,000 columns after summing 2,001.
# The last sample has no next column. Its extra contribution is zero.
read_cells <- function(path) {
  stream <- file(path,"r")
  on.exit(close(stream))
  readLines(stream,n=3L)
  values <- lapply(seq_len(nrow(coords)),function(i) {
    bins <- scan(text=readLines(stream,n=1L),what=double(),sep="\t",quiet=TRUE)
    stopifnot(length(bins)==sum(design$bins),!anyNA(bins))
    by_library <- matrix(bins,nrow=2000L)
    within <- colSums(by_library)
    extra <- c(by_library[1L,-1L],0)
    data.table(row=i,Coordinate=coords$Coordinate[i],name=design$name,
        corrected=within,added=extra,historical=within+extra)
  })
  stopifnot(length(readLines(stream,n=1L))==0L)
  rbindlist(values)
}
values <- read_cells(text_matrix)
values[,relative:=fifelse(corrected>0,added/corrected,NA_real_)]
assignments <- merge(values,design[,.(name,mark,genotype,next_sample)],by="name")
impact <- assignments[,.(measurements=.N,affected=sum(added>0),false_nonzero=sum(corrected==0 & added>0),
       max_relative=max(relative,na.rm=TRUE),largest_extra=max(added)),by=.(mark,genotype)]
print(impact)
print(assignments[order(-relative)][1:3])
write_precise(values,file.path(dest,"worksheet_tallies.tsv.gz"))
write_precise(impact,file.path(dest,"worksheet_impact.tsv"))
cat("Saved measured and corrected worksheet sums in",dest,"\n")
