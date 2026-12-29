# 29_chromhmm/section_29ch02_heatmap_values.R
# What signal did each stored heatmap actually show?
# Unit    one 10 bp bin, state segment and plotted animal
# Inputs  29ch01 tables and the original deepTools matrices
# Outputs one profile per matrix in tables/heatmaps and per-sample means
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch02_heatmap_values.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("29_chromhmm/heatmap_measurements.R")
matrices <- fread(file.path(out,"matrices.tsv"))
libraries <- fread(file.path(out,"matrix_libraries.tsv"))
segments <- fread(file.path(out,"state_segments.tsv.gz"))
dest <- file.path(out,"heatmaps")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_STATE_WORKERS","1"))
chunk <- 500L
selected <- Sys.getenv("BAP1_STATE_MATRICES")

# 29ch02.1  Locate the bivalent sample boundaries ----
# A 10 kb row contains 1,000 bins for each sample. The first
# column begins 5 kb before the segment center. Read the matrix
# directly because similarly named files can differ in coverage.
version <- "matrix_Bullarda__h2ak119ub_state3_bivalent.gz"
example <- matrices[matrix==version]
handle <- gzfile(example$path,"rt")
lines <- readLines(handle,n=2L)
close(handle)
fields <- strsplit(lines[2L],"\t",fixed=TRUE)[[1L]]
bins <- as.numeric(fields[-(1:6)])
cat("First coordinates",fields[1:3],"\n")
print(c(window=mean(bins[1:1000]),centre=mean(bins[451:550])))
print(libraries[matrix==version,.(position,label,date)])

# 29ch02.2  Extract every row and retain its BED index ----
# Rows have equal weight, including zeros. Very wide matrices
# stay on disk except for the current chunk. Restricting by
# exact filename is available for rechecking individual inputs.
if (nzchar(selected)) matrices <- matrices[matrix %in% strsplit(selected,",",fixed=TRUE)[[1]]]
stopifnot(nrow(matrices)>0)
# Start with the two S3 versions to make the identity check possible
# while the larger, denser heterochromatin matrices are being read.
priority <- matrices$mark=="H2AK119ub" & grepl("state3_bivalent",matrices$matrix)
priority_order <- order(!priority,-matrices$rows,matrices$matrix)
read_one <- function(i) {
  record <- matrices[i]
  animals <- libraries[matrix==record$matrix][order(position)]
  bed <- segments[id==record$id]
  measured <- read_state_matrix(record,animals,bed,chunk=chunk)
  name <- sub("[.]gz$",".rds",record$matrix)
  saveRDS(measured,file.path(dest,name))
  data.table(matrix=record$matrix,label=animals$label,
       window=colMeans(measured$profile),centre=colMeans(measured$profile[451:550,,drop=FALSE]),
       rows=nrow(measured$keys),reordered=sum(measured$keys$bed_row!=seq_len(nrow(measured$keys))))
}
computed <- parallel::mclapply(priority_order,read_one,mc.cores=workers,mc.preschedule=FALSE)
failed <- vapply(computed,function(x) is.null(x) || inherits(x,"try-error"),TRUE)
if (any(failed)) {
  print(computed[failed])
  stop("Inspect the failed heatmap above")
}
means <- rbindlist(computed)
print(means[matrix==version])
if (!nzchar(selected)) write_precise(means,file.path(out,"matrix_means.tsv"))
cat("Saved row and column profiles in",dest,"\n")
