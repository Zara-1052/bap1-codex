# 67_snp_blocks/fragment_queries.R
# Decode one chromosome. A fragment is an outer start and length.
# Counts use the right central base of an even-length fragment.
fragment_chromosome <- function(path,code) {
  arrow <- reticulate::import("pyarrow",convert=FALSE)
  arrow$set_cpu_count(1L)
  arrow$set_io_thread_count(1L)
  pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
  table <- pq$read_table(path,columns=as.list(c("ch","left","span","mapq")),
                          filters=list(reticulate::tuple("ch","=",as.integer(code))),use_threads=FALSE)
  rows <- data.table::as.data.table(reticulate::py_to_r(table$to_pandas(use_threads=FALSE)))
  stopifnot(all(rows$ch==code))
  rows
}
midpoint_counts <- function(midpoints,starts,ends) {
  # For [start,end), subtract the number of points strictly left
  # of start from the number strictly left of end.
  findInterval(ends,midpoints,left.open=TRUE)-findInterval(starts,midpoints,left.open=TRUE)
}
peak_catalog <- function() {
  data <- as.data.frame(readRDS("07_regional_counts/tables/adult_peaks_keys.rds"))
  data$class <- tolower(sub("K119ub_","",data$Annotation))
  stopifnot(all(data$zero_based_start==data$start-1L),all(data$end==data$exclusive_end),
            !anyDuplicated(data[c("chrom","start","end")]))
  data
}
