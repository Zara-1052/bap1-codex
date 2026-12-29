# 63_chromatin_identity/section_63d_public_counts.R
# How strongly do duplicate definitions affect the public adult chromatin counts?
# Unit    One MAPQ-qualified autosomal fragment, assigned by its right central base.
# Inputs  20a public sample key and retained adult PRJNA1418631 fragment tables.
# Outputs 63_chromatin_identity/tables/parquet_counts.tsv and public_direction.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63d_public_counts.R

source("shared/precision.R")
source("shared/formats.R")
source("63_chromatin_identity/locus_windows.R")
out <- "63_chromatin_identity/tables"
metadata <- read.delim("20_fragments/tables/public_metadata.tsv")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
directories <- file.path(work,c("retained/fragments","retained/opus/fragments_me3_adult"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. Only autosomes are present in the retained fragments. Carry sex and
# collection from the accession record. Keep both independent archive roots.
files <- unlist(lapply(directories,function(d) sort(Sys.glob(file.path(d,"*.parquet")),method="radix")))
runs <- sub("[.]parquet$","",basename(files))
stopifnot(!anyDuplicated(runs),!anyDuplicated(metadata$run_accession))
selected <- metadata[match(runs,metadata$run_accession),]
stopifnot(!anyNA(selected$public_name))
libraries <- data.frame(library=selected$public_name,run=runs,path=files,date=selected$collection_date,
                        sex_meta=selected$sex)
print(head(libraries[c("library","run","date","sex_meta")]))

# 2. The reader decodes a single chromosome. Apply the mapping threshold
# in R. Compare counting every fragment with collapsing duplicates by
# endpoints alone or by endpoints plus the read-one orientation.
public_counts <- function(row) {
  arrow <- reticulate::import("pyarrow.parquet",convert=FALSE)
  fields <- c("ch","left","span","mapq","fwd_r1")
  counts <- matrix(0,nrow(locus_windows),3L,dimnames=list(NULL,c("raw","ns","st")))
  for (chrom in unique(locus_windows$chrom)) {
    number <- as.integer(sub("chr","",chrom))
    data <- arrow$read_table(row$path,columns=as.list(fields),use_threads=FALSE,
                             filters=list(reticulate::tuple("ch","=",number)))
    pairs <- reticulate::py_to_r(data$to_pandas(use_threads=FALSE))
    stopifnot(all(pairs$ch==number))
    good <- pairs$mapq>=30L
    pos <- pairs$left+pairs$span%/%2L
    for (k in which(locus_windows$chrom==chrom)) {
      region <- locus_windows[k,]
      use <- good & pos>=region$start & pos<region$end
      keys <- pairs[use,c("left","span","fwd_r1")]
      counts[k,] <- c(nrow(keys),nrow(unique(keys[1:2])),nrow(unique(keys)))
    }
  }
  direction <- row["library"]
  for (i in 1:4) {
    label <- c("core","Ld","pr","R")[i]
    for (key in colnames(counts)) direction[[paste(key,label,sep="_")]] <- counts[i,key]
  }
  for (name in locus_order) {
    use <- locus_windows$region==name
    row[[paste0("frag_",name)]] <- sum(counts[use,"raw"])
    row[[paste0("col_",name)]] <- sum(counts[use,"ns"])
  }
  cat(row$library,row$run,"core",row$frag_core,"collapsed",row$col_core,"\n")
  list(main=row,direction=direction)
}
records <- parallel::mclapply(seq_len(nrow(libraries)),function(i) public_counts(libraries[i,]),
                              mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(records,is.list,TRUE))
if (length(bad)) stop(libraries$run[bad[1]]," ",records[[bad[1]]])
counts <- do.call(rbind,lapply(records,"[[","main"))
direction <- do.call(rbind,lapply(records,"[[","direction"))
write_precise(counts,file.path(out,"parquet_counts.tsv"))
write_precise(direction,file.path(out,"public_direction.tsv"))
cat(nrow(counts),"libraries,",sum(direction$st_core-direction$ns_core),
    "additional orientation-specific core fragments. Saved to",out,"\n")
