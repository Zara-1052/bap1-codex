# 24_scale/section_24c_fragment_coverage.R
# Could fragment length alter the apparent depth of a library?
# Unit: every 50 bp bin touched by a fragment in an adult H2AK119ub library.
# Inputs: 22d library key and public paired-fragment Parquet files.
# Outputs: coverage files by chromosome and tables/trace/depth_*.tsv.
# Working directory: research/R
# Rscript 24_scale/section_24c_fragment_coverage.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "24_scale/tables/trace"
coverage <- Sys.getenv("BAP1_SCALE_BINS",file.path(out,"coverage"))
dir.create(coverage,recursive=TRUE,showWarnings=FALSE)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sizes <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
libraries <- fread("22_ubiquitin/tables/library_key.tsv")[stage=="adult" & mark=="ub"]
libraries[,lib:=sub("H2AK119ubLate","",library)]
setorder(libraries,lib)
stopifnot(nrow(libraries)==12L,!anyDuplicated(libraries$lib))
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) libraries <- libraries[lib %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(libraries)>0L)
print(libraries[,.(lib,srr,genotype,date)])

# 24c.1  Add one count to each bin intersected by [left,left+span) ----
# The midpoint in 22d contributes once. Here a long fragment contributes
# several times. A step at each endpoint and a cumulative sum recover the
# multiplicity, including several records whose bins begin together.
overlap_coverage <- function(fragments,n_bins) {
  first <- fragments$left %/% 50L + 1L
  after <- (fragments$left + fragments$span - 1L) %/% 50L + 2L
  stopifnot(all(first >= 1L & after <= n_bins + 1L))
  x <- cumsum(tabulate(first,nbins=n_bins) - tabulate(after,nbins=n_bins))
  stopifnot(all(x >= 0L),sum(x)==sum(after-first))
  x
}

# 24c.2  Preserve both the lab-like count and the stringent count ----
# A chromosome is part of the duplicate key. Sorting by endpoints, then
# quality, leaves the highest-MAPQ record last for each unique span.
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  fragments <- library_fragments(sample,work,pair_dir="")
  print(head(fragments))
  rows <- split(seq_len(nrow(fragments)),fragments$ch)
  diagnostics <- list()
  for (j in 1:19) {
    chr <- mouse_autosomes[j]
    records <- fragments[rows[[as.character(j)]]]
    unique_high <- records[quality_filters(records)$q30_dedup]
    n <- ceiling(sizes[V1==chr,V2]/50)
    all_pairs <- overlap_coverage(records,n)
    q30u <- overlap_coverage(unique_high,n)
    stopifnot(all(q30u <= all_pairs))
    counts <- list(frag_all=all_pairs,frag_q30u=q30u)
    destination <- file.path(coverage,paste0(sample$lib,"_",chr,".rds"))
    compressed <- gzfile(destination,"wb",compression=1L)
    saveRDS(counts,compressed)
    close(compressed)
    diagnostics[[chr]] <- data.table(lib=sample$lib,srr=sample$srr,chrom=chr,n_bins=n,
       n_all=nrow(records),n_unique=nrow(unique_high),bins_all=sum(all_pairs),bins_unique=sum(q30u))
  }
  depth <- rbindlist(diagnostics)
  print(depth[,.(fragments=sum(n_all),unique_q30=sum(n_unique),bins_per_pair=sum(bins_unique)/sum(n_unique))])
  fwrite(depth,file.path(out,paste0("depth_",sample$lib,".tsv")),sep="\t")
  cat(format(Sys.time()),sample$lib,"saved in",coverage,"\n")
  rm(fragments,rows)
  gc()
}
