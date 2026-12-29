# 24_normalization/section_24nb_recount.R
# Which fragments contribute to each candidate normalization?
# Unit is one retained autosomal pair, then a bin, peak or genomic class.
# Inputs are the 24na panel, 20a public fragments and 27e ESC endpoints.
# Outputs are one compressed count list per sample in tables/counts and
# retained indices of the three 1.45-million-fragment draws.
# Working directory is research/R
# Rscript 24_normalization/section_24nb_recount.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/endpoint_counts.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"counts")
dir.create(out,showWarnings=FALSE)
libraries <- fread(file.path(root,"libraries.tsv"),na.strings="NA")
panels <- readRDS(file.path(root,"peaks.rds"))
hox <- fread(file.path(root,"hox.tsv"))
# The default runs all libraries. Re-run one changed sample by its
# immutable run accession or a comma-separated list of such IDs.
subset_runs <- Sys.getenv("BAP1_NORM_RUNS")
if (nzchar(subset_runs)) {
  ids <- strsplit(subset_runs,",",fixed=TRUE)[[1L]]
  stopifnot(all(ids %in% libraries$run))
  libraries <- libraries[run %in% ids]
}
target <- 1450000L
seeds <- 1:3

# 24nb.1  Inspect one library's eligibility and midpoint convention ----
# Adult midpoints use left + floor(length/2). The calibrated ESC
# comparison takes the other central base of an even fragment and
# includes duplicate-marked pairs, consistently with the spike counts.
first <- usable_fragments(libraries[1L])
print(head(first$data))
cat(first$original,"input rows,",first$passed,"pass,",nrow(first$data),"kept\n")

# 24nb.2  Reuse a single random indicator per fragment across all its bins ----
# The seed restarts at each library, as in the original sensitivity.
# A probability rounded to five decimals gives a random retained count.
for (i in seq_len(nrow(libraries))) {
  library <- libraries[i]
  fragments <- if (i==1L) first else usable_fragments(library)
  data <- fragments$data
  n <- nrow(data)
  panel <- panels[[paste(library$system,library$mark,sep="_")]]
  stopifnot(nrow(panel)>0L)
  draws <- list(full=list(sample=NULL,probability=NA_real_))
  if (library$system=="adult" && library$mark=="H2AK119ub") {
    for (seed in seeds) draws[[paste0("s",seed)]] <- thin_fragments(n,target,seed)
  }
  counts <- setNames(vector("list",length(draws)),names(draws))
  rows <- split(seq_len(n),factor(data$ch,levels=1:19))
  for (j in 1:19) {
    chr <- mouse_autosomes[j]
    territory <- readRDS(file.path(root,"masks",paste0(library$system,"_",chr,".rds")))
    chosen <- rows[[j]]
    x <- data[chosen]
    peaks <- panel[chrom==chr]
    clusters <- hox[ch==j]
    for (scenario in names(draws)) {
      f <- if (scenario=="full") x else x[chosen %in% draws[[scenario]]$sample]
      counts[[scenario]][[chr]] <- count_chromosome(f,territory,peaks,clusters,library$system)
    }
  }
  for (scenario in names(counts)) {
    summary <- Reduce(`+`,lapply(counts[[scenario]],"[[","stats"))
    accepted <- if (scenario=="full") n else length(draws[[scenario]]$sample)
    stopifnot(sum(summary[paste0("n_",class_names)])==accepted,
              summary[["N"]]==accepted-summary[["n_unreadable"]])
    cat(library$name,scenario,n,"candidates,",accepted,"retained,",summary[["N"]],"readable\n")
  }
  result <- list(library=library,original=fragments$original,passed=fragments$passed,
                 eligible=n,draws=draws,counts=counts)
  saveRDS(result,file.path(out,paste0(library$run,".rds")))
  if (i==1L) first <- NULL
  gc()
}
cat("Saved counts for",nrow(libraries),"libraries in",out,"\n")

