# From research/R run   Rscript verification/rna/check_60m2.R
out <- "60_composition/tables"
source_files <- c("../investigations/composition/README.md",
  "../notebook/Sources/05 - Investigations/Composition/Study - Composition - Overview.md",
  "../notebookLM/v1/Study - Composition - Collection 01.md",
  "../notebookLM/v2/Study - Composition - Collection 01.md")
current <- read.delim(file.path(out,"shared_count_summary.tsv"))
before <- list()
for (file in source_files) {
  doc <- readLines(file)
  row <- grep("^\\| (All 12, calibrated|All 12, raw|Shared positions in )",doc)
  stopifnot(length(row) == nrow(current))
  fields <- do.call(rbind,strsplit(doc[row],"|",fixed = TRUE))
  counts <- do.call(rbind,strsplit(gsub(",","",fields[,3]),"/",fixed = TRUE))
  before[[file]] <- data.frame(path = file,line = row,support = current$support,
    old_loss = as.integer(counts[,1]),old_gain = as.integer(counts[,2]),center_pp = as.numeric(fields[,4]),
    flank_pp = as.numeric(fields[,5]),range_pp = as.numeric(fields[,6]),
    new_loss = current$loss,new_gain = current$gain,
    center_change = round(current$center_pp,2)-as.numeric(fields[,4]),
    flank_change = round(current$flank_pp,2)-as.numeric(fields[,5]),
    range_change = round(current$reference_range_pp,2)-as.numeric(fields[,6]))
}
changes <- do.call(rbind,before)
print(changes[changes$old_loss != changes$new_loss, ])
stopifnot(all(changes$new_gain == changes$old_gain),
          all(changes$new_loss-changes$old_loss == ifelse(changes$support == "nine",-16L,0L)),
          all(changes$center_change == 0),all(changes$flank_change == 0),all(changes$range_change == 0))
readr::write_tsv(changes,"verification/rna/60m2_reported_counts.tsv",num_threads = 1)
