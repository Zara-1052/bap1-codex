# 56_gabel/section_56ga03_earlier_stops.R
# Historical replay only. Why did an individual-coordinate assumption fail?
# Unit: one reported CG position from either 8-week tissue file.
# Inputs: 56ga01 release registry and 46d reciprocal arm assignments.
# Outputs: 56_gabel/historical/repeats.tsv and registry_dimensions.tsv.
# Keep this optional section outside the recommended measurement order.
# Working directory: research/R
# Rscript 56_gabel/section_56ga03_earlier_stops.R

source("56_gabel/mm9_calls.R")
folder <- "56_gabel/historical"
dir.create(folder,showWarnings=FALSE)
samples <- read.delim(file.path(gabel_tables,"gabel_inputs.tsv"))
younger <- subset(samples,series=="GSE60062")
stopifnot(identical(younger$gsm,gabel_ids[5:6]))

# 1. A strict increase of positions per chromosome was valid in each
# older library. It stops in the first block of the younger cerebellum
# file. Inspect the adjacent observations before summing them in 02.
first_duplicate <- function(j) {
  path <- file.path(gabel_directory,younger$name[j])
  handle <- gzfile(path,"rt")
  on.exit(close(handle))
  x <- read_gabel_rows(readLines(handle,n=800000L))
  rejected <- which(x$chrom[-1L]==head(x$chrom,-1L) & diff(x$p)<=0L)+1L
  i <- rejected[1]
  stopifnot(x$p[i]==x$p[i-1L],x$base[i]==x$base[i-1L])
  rows <- which(x$chrom==x$chrom[i] & x$p==x$p[i])
  data.frame(gsm=younger$gsm[j],row=rows,x[rows,],pooled_m=sum(x$m[rows]),pooled_n=sum(x$n[rows]))
}
repeats <- do.call(rbind,lapply(1:2,first_duplicate))
print(repeats)
write_precise(repeats,file.path(folder,"repeats.tsv"))

# 2. The initial pooled revision tried to allocate an array with the
# fourth registry field, a vector of strand flags, as its first dimension.
# Inspect dimensions without allocating that invalid array. The valid
# count of grid positions is the fifth field used in 02.
dimensions <- do.call(rbind,lapply(autosomes,function(chr) {
  lookup <- gabel_map(chr)
  invalid <- lookup[[4]]
  corrected <- lookup[[5]]
  stopifnot(is.logical(invalid),length(invalid)>1L,length(corrected)==1L,corrected>0,
            all(lookup$slot>=1L & lookup$slot<=corrected))
  data.frame(chrom=chr,flags=length(invalid),reversed=sum(invalid),grid_positions=corrected)
}))
print(head(dimensions))
write_precise(dimensions,file.path(folder,"registry_dimensions.tsv"))
cat("The first pooled series cannot be read as a strictly increasing list. Details in",folder,"\n")
