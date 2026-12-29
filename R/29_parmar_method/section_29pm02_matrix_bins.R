# 29_parmar_method/section_29pm02_matrix_bins.R
# Does taking 2,001 consecutive values include part of the next animal?
# Unit    one region and one sample's 2,000 length-scaled bins
# Inputs  29pm01 rosters and both short BEDs, 12 BigWigs, computeMatrix 3.5.6
# Outputs deepTools matrices and separate correct and overlapping sums
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm02_matrix_bins.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
tool <- Sys.getenv("BAP1_COMPUTEMATRIX","/home/ubuntu/miniconda3/envs/deeptools_env/bin/computeMatrix")
dest <- file.path(out,"deepTools")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
Sys.setenv(MPLCONFIGDIR=tempdir(),PYTHONDONTWRITEBYTECODE="1")
libraries <- fread(file.path(out,"libraries.tsv"))
print(system2(tool,"--version",stdout=TRUE))
body_bp <- 20000L
bin_bp <- 10L
n_bins <- body_bp %/% bin_bp

# 29pm02.1  Keep the 50-row timing trial separate from the planned draw ----
# Each BED row spans a full region. No flanking bases enter. Missing
# track values become zero. A row without signal in any animal drops
# out. Retain the sorted BED so that row identifiers can be recovered.
run_matrix <- function(panel) {
  input <- file.path(out,paste0(panel,".bed"))
  paths <- file.path(dest,paste0(panel,c(".mat.gz",".tab",".sorted.bed")))
  settings <- c("scale-regions","-p",1L,"-R",input,"-S",libraries$plotted,
     "--upstream",0L,"--downstream",0L,"--regionBodyLength",body_bp,"--binSize",bin_bp,
     "-o",paths[1L],"--outFileNameMatrix",paths[2L],"--outFileSortedRegions",paths[3L],
     "--missingDataAsZero","--skipZeros")
  cat(format(Sys.time()),tool,paste(settings,collapse=" "),"\n")
  status <- system2(tool,settings)
  if (status!=0L) stop(panel," failed with computeMatrix status ",status)
  paths[1L]
}
pilot <- run_matrix("pilot")
validation <- run_matrix("validation")

# 29pm02.2  Read the physical column boundaries before adding values ----
# deepTools stores genomic coordinates in six columns before the
# sample blocks. Read without relabeling repeated bin headers.
read_matrix <- function(path) {
  handle <- gzfile(path,"rt")
  on.exit(close(handle))
  text <- readLines(handle,n=1L)
  stopifnot(startsWith(text,"@"))
  header <- jsonlite::fromJSON(substring(text,2L))
  stopifnot(all(header$body==body_bp),all(header$upstream==0),all(header$downstream==0),
    all(header[["bin size"]]==bin_bp),header[["missing data as zero"]],header[["skip zeros"]],
    identical(header$sample_labels,libraries$label),
    identical(as.integer(header$sample_boundaries),0:12*n_bins))
  lines <- strsplit(readLines(handle),"\t",fixed=TRUE)
  keys <- do.call(rbind,lapply(lines,head,n=6L))
  values <- t(vapply(lines,function(x) as.numeric(x[-(1:6)]),numeric(12*n_bins)))
  stopifnot(!anyNA(values))
  list(header=header,keys=keys,values=values)
}
example <- read_matrix(pilot)
print(example$keys[1,])
print(example$values[1,(n_bins-2L):(n_bins+2L)])
cat("Control 1, correct and historical sums",sum(example$values[1,1:n_bins]),
    sum(example$values[1,1:(n_bins+1L)]),"\n")

# 29pm02.3  Measure leakage of the first value of the following library ----
# The last animal is unaffected. Show an added nonzero bin on its
# own when the correct sum is zero. Its relative difference is undefined.
tally <- function(m) {
  rbindlist(lapply(seq_len(nrow(libraries)),function(j) {
    first <- (j-1L)*n_bins+1L
    last <- j*n_bins
    total <- rowSums(m$values[,first:last,drop=FALSE])
    extra <- if (j==nrow(libraries)) 0 else m$values[,last+1L]
    data.table(chrom=m$keys[,1],start=as.integer(m$keys[,2]),end=as.integer(m$keys[,3]),
      lib=libraries$lib[j],correct=total,first_next=extra,overlapping=total+extra)
  }))
}
cells <- rbindlist(list(pilot=tally(example),validation=tally(read_matrix(validation))),idcol="panel")
cells[,relative_change:=fifelse(correct>0,first_next/correct,NA_real_)]
print(cells[,.(n=.N,median_relative=median(relative_change,na.rm=TRUE),
               largest_relative=max(relative_change,na.rm=TRUE),
               false_signal=sum(first_next>0 & correct==0)),by=panel])
write_precise(cells,file.path(out,"matrix_tallies.tsv.gz"))
cat("Saved both panels in",dest,"and their measurements in",out,"\n")
