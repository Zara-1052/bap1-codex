# Rscript verification/external/check_59de.R
# Exact files, integer counts, filtering totals and individual-cell
# identities. Only the original array containers use compressed NPZ.
source("verification/core/compare.R")
source("shared/precision.R")
source("59_masking/fragment_positions.R")
data.table::setDTthreads(1L)
reference <- "../investigations/masking/results"
staging <- file.path(work_root,"retained/masking/windows")
replay <- "verification/external/iterations/59"
tables <- list()
full <- read_tsv(file.path(mask_tables,"library_depth.tsv"))
checks <- digest <- list()
programs <- c(basis="../investigations/acquisition/results/windows.parquet",
              helper="../investigations/acquisition/midpoints.py",script="../investigations/masking/contrasts.py")
version <- vapply(programs,file_sha,"")
for (tag in c(names(pairs_by_study),"start")) {
  examples <- list()
  for (index in paired_indices(tag)) {
    ids <- if (tag=="start") first_inputs[[index]] else pairs_by_study[[tag]]
    i <- match(paired_tag(ids,index),paired_tag(full$number,full$index))
    examples[[index]] <- full[i, ]
  }
  candidates <- do.call(rbind,examples)
  old <- read_tsv(file.path(reference,paste0("paired_counts_",tag,".tsv")))
  for (column in names(programs)) stopifnot(all(old[[column]]==version[[column]]))
  fields <- setdiff(names(old),c(names(programs),"hash","bytes"))
  tables[[tag]] <- compare_tables(candidates[fields],old[fields],paste(tag,"libraries"))
}
for (i in seq_len(nrow(full))) {
  sample <- full[i, ]
  tag <- paired_tag(sample$number,sample$index)
  record <- jsonlite::fromJSON(file.path(staging,paste0(tag,".json")))
  file <- file.path(staging,paste0(tag,".npz"))
  stopifnot(file.size(file)==record$size,file_sha(file)==record$hash,record$inputs$source==sample$source)
  original <- read_npz(file)
  data <- fragment_counts(sample)
  stopifnot(identical(data$sample,tag),identical(original$bands,mask_bands),
          identical(original$rules,mask_rules),all(original$totals==data$totals[mask_rules]))
  if (!all(dim(original$frame)==dim(data$frame)) || any(data$frame!=original$frame)) {
    print(head(which(data$frame!=original$frame,arr.ind=TRUE)))
    stop("Mismatch in ",tag)
  }
  checks[[tag]] <- data.frame(tag,archived=file_sha(file),cells=length(data$frame),
      maximum=max(data$frame),failed=sum(data$frame!=original$frame))
  digest[[tag]] <- data.frame(run=sample$run,index=sample$index,n=length(data$landmarks),
        digest=digest::digest(writeBin(as.integer(data$landmarks),raw(),size=4L,endian="little"),
                              algo="sha256",serialize=FALSE))
}
known <- read_tsv(file.path(replay,"summit_counts.tsv"))
tables$markers <- compare_tables(do.call(rbind,digest),known,"marker counts",c("run","index"))
write_precise(do.call(rbind,checks),"verification/external/59e_cells.tsv")
print(c(tiles=sum(do.call(rbind,checks)$cells),summits=sum(known$n)))
save_comparison(do.call(rbind,tables),"verification/external/59de.tsv")
