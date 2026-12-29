# 87_activity_history/section_87t02_fragment_matrix.R
# How do the core and the neighboring bands compare before normalization?
# Unit: one summit and library. One midpoint per unique high-quality pair.
# Inputs: 87t01 sites and library key, original paired fragment files.
# Outputs: 87_activity_history/tables/{matrix.rds,libraries.tsv,proper.rds}
# Working directory: research/R
# Rscript 87_activity_history/section_87t02_fragment_matrix.R

source("87_activity_history/history_counts.R")
sites <- load_history("sites")
samples <- read.delim(file.path(history_tables,"library_key.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Read only the four fields that identify a fragment and its
# minimum mate mapping quality. For acetylation use 2–10 kb flanks,
# for ubiquitin 1–3 kb. Both use the same 1,001 bp core.
one_library <- function(i) {
  file <- file.path(history_work,samples$fragment_file[i])
  data <- read_parquet(file,c("ch","left","span","mapq"))
  results <- measure_history(data,sites,samples$mark[i])
  results$sha256 <- digest::digest(file=file,algo="sha256",serialize=FALSE)
  cat(sprintf("%s  %d proper, %d unique fragments\n",samples$sample[i],nrow(data),results$total))
  results
}
result <- parallel::mclapply(seq_len(nrow(samples)),one_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(samples$sample[bad[1]]," ",result[[bad[1]]])

# 2. The denominator for this comparison is every qualifying midpoint
# on the 19 autosomes. Preserve the number in readable bins separately.
matrix <- proper <- sites
for (i in seq_along(result)) {
  label <- samples$sample[i]
  matrix[[label]] <- result[[i]]$core
  matrix[[paste0(label,"_outer")]] <- result[[i]]$flanks
  proper[[label]] <- result[[i]]$all
}
samples$total <- vapply(result,"[[",0,"total")
samples$sha256 <- vapply(result,"[[","","sha256")
ratio <- samples$readable_total/samples$total
stopifnot(min(ratio)>.90,max(ratio)<1.01)
print(head(matrix[,1:9]))
print(range(ratio))
saveRDS(matrix,file.path(history_tables,"matrix.rds"))
saveRDS(proper,file.path(history_tables,"proper.rds"))
write_precise(samples,file.path(history_tables,"libraries.tsv"))
cat(nrow(sites),"sites and",nrow(samples),"independently read midpoint tables in",history_tables,"\n")
