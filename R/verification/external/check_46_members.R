# Rscript verification/external/check_46_members.R
# Identity checks over ordered integer position and test-fold pairs.
source("verification/core/compare.R")
source("46_ring_dna/continuous_design.R")
tables <- "46_ring_dna/tables"
groups <- read_tsv(file.path(tables,"continuous_groups.tsv.gz"))
records <- list()
for (method in c("linear","tree")) {
  data <- readRDS(file.path(tables,paste0(method,"_members.rds")))
  for (i in seq_len(nrow(data$jobs))) {
    j <- data$jobs[i, ]
    idx <- data$index[[i]]
    stopifnot(all(groups[[j$panel]][idx]))
    values <- as.integer(rbind(idx-1L,groups$fold[idx]))
    raw <- writeBin(values,raw(),size=4L,endian="little")
    vars <- continuous_variables(j$stage,j$source,j$select,endsWith(j$panel,"_gene"))
    records[[length(records)+1L]] <- data.frame(method,j[c("panel","stage","source","select","n")],
       mask=digest::digest(raw,algo="sha256",serialize=FALSE),
       variables=paste(unlist(vars,use.names=FALSE),collapse=","))
  }
}
x <- do.call(rbind,records)
data.table::fwrite(x,"verification/external/46_assignments.tsv",sep="\t")
ev <- compare_tables(x,"verification/external/iterations/ring_source/source_sets.tsv","folds",
                c("method","panel","source","stage","select"))
save_comparison(ev,"verification/external/46_members.tsv")
