# 22_ubiquitin/section_22d_early_segments.R
# Which P12 H3K27me3 baseline was actually used for the matching audit?
# Unit: one library’s count in a constant-class, constant-overlay segment.
# Inputs: 22a segment IDs, 20b paired files and the 22d library registry.
# Outputs: tables/historical/segments and matched_depth_versions.tsv.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22d_early_segments.R
# Historical reproduction only. The full-pair counts are in 22d.

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR")
out <- "22_ubiquitin/tables"
destination <- file.path(out,"historical/segments")
dir.create(destination,showWarnings=FALSE,recursive=TRUE)
metadata <- fread(file.path(out,"library_key.tsv"))[stage=="P12"]
segment <- lapply(mouse_autosomes,function(chr) {
  readRDS(file.path(out,"labels",paste0(chr,".rds")))$segment
})
n_segments <- max(vapply(segment,max,numeric(1))) + 1L

# 22d.i  Recover the older input used by the audit ----
# In this branch read 1 had to have positive TLEN. The recorded directory
# was replaced with corrected files after those measurements were made.
# Positive TLEN must be applied before collapsing coincident endpoints.
count_earlier <- function(meta) {
  records <- library_fragments(meta,work,pair_dir)
  old <- records[tlen_pos == 1L & mapq >= 30L]
  single <- old[!duplicated(old,by=c("ch","left","span"))]
  mid <- single$left + single$span%/%2L
  index <- split(seq_len(nrow(single)),single$ch)
  selected <- lapply(seq_along(segment),function(i) {
    bin <- pmin(mid[index[[as.character(i)]]]%/%50L+1L,length(segment[[i]]))
    segment[[i]][bin]
  })
  decoded <- unlist(selected,use.names=FALSE)
  result <- tabulate(decoded+1L,nbins=n_segments)
  stopifnot(sum(result)==sum(decoded>=0L))
  saveRDS(result,file.path(destination,paste0(meta$library,".rds")))
  total <- readRDS(file.path(out,"counts",paste0(meta$library,".rds")))
  earlier <- readRDS(file.path(out,"counts/historical",paste0(meta$library,".rds")))
  stopifnot(sum(result)==earlier$counts$readable_total,all(result<=total$segment_counts))
  cat(format(Sys.time()),meta$library,sum(result),"historical to",sum(total$segment_counts),"full\n")
  data.table(library=meta$library,half=sum(result),full=sum(total$segment_counts),
             changed=sum(result!=total$segment_counts),previously_zero=sum(result==0 & total$segment_counts>0))
}
comparison <- rbindlist(lapply(seq_len(nrow(metadata)),function(i)count_earlier(metadata[i])))
fwrite(comparison,file.path(out,"matched_depth_versions.tsv"),sep="\t")
print(comparison)
cat("Saved historical segment counts under",destination,"\n")
