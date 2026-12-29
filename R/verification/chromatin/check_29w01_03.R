source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_polycomb/tables/window_rna"
# The original RNA featureCounts output and an independent R
# alignment-level reconstruction must agree exactly at every key.
# TMM and reported proportions allow 6e-15 relative, 1e-15 absolute
# for decimal formatting of a common ratio and effective depth.
measure <- new("window_rna_counts.tsv.gz")
compare_tables("29w01_counts",measure,old("window_rna_counts.tsv.gz"),"id")
compare_tables("29w01_depth",new("window_rna_metadata.tsv"),old("window_rna_metadata.tsv"),"sample",
               c("TMM","effective"),rtol=6e-15)
compare_tables("29w01_qc",new("window_rna_qc.tsv"),old("window_rna_qc.tsv"),"Status")
files <- new("bam_files.tsv")
receipt <- record("../investigations/contacts/results/rna_bin_sources.tsv")
receipt <- receipt[match(basename(files$path),basename(path))]
stopifnot(all(files$bytes==receipt$bytes),all(files$sha256==receipt$sha256))
for (name in c("windows","units","unit_summary")) {
  file <- paste0("mask_",name,if (name=="unit_summary") ".tsv" else ".tsv.gz")
  a <- new(file)
  b <- old(file)
  key <- intersect(c("key","chrom","start","end","region","panel"),names(b))
  real <- intersect(c("mean","q10","median","q90","hidden_fraction"),names(b))
  compare_tables(paste0("29w03_",name),a,b,key,real,atol=1e-15,rtol=6e-15,
                 thresholds=list(hidden_fraction=c(0,.5,1)))
}
if (Sys.getenv("BAP1_DIRECT_BAM")=="1") {
  samples <- new("window_rna_metadata.tsv")$sample
  direct <- lapply(samples,function(label) {
    counts <- readRDS(file.path(out,"direct",paste0(label,".rds")))
    stopifnot(identical(counts$regions,measure$id),counts$sample==label)
    counts
  })
  calculated <- do.call(cbind,lapply(direct,"[[","counts"))
  colnames(calculated) <- samples
  compare_tables("29w02_direct",cbind(measure[,.(id)],as.data.table(calculated)),measure[,c("id",samples),with=FALSE],"id")
  measure[,overall:=rowSums(.SD),.SDcols=samples]
  chosen <- sort(unique(measure[,.(i=.I[c(.N%/%2L+1L,which.max(overall))]),by=.(chrom,region)]$i))
  spot <- rbindlist(lapply(samples,function(name) {
    data.table(sample=name,id=measure$id[chosen],chrom=measure$chrom[chosen],start=measure$start[chosen],
               end=measure$end[chosen],pysam=calculated[chosen,name],
               featureCounts=measure[[name]][chosen],difference=measure[[name]][chosen]-calculated[chosen,name])
  }))
  compare_tables("29w02_spot",spot,old("window_rna_verified.tsv.gz"),c("sample","id"))
}
cat("RNA sample links, genomic positions, visibility and all requested measurement comparisons passed.\n")
