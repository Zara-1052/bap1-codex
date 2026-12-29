# Ordered count and coordinate checks for 76b and 76f.
# Reference positions were hashed with int32 little-endian encoding.
compare_support <- function(kind) {
  signature <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                            algo="sha256",serialize=FALSE)
  rows <- list()
  original <- read_tsv("verification/external/iterations/76/support.tsv")
  for (chr in chromosomes) {
    positions <- measured(chr)$pos
    selections <- readRDS(file.path(control_root,"support",paste0(kind,"_",chr,".rds")))
    for (label in names(selections)) {
      choice <- selections[[label]]
      meta <- choice$meta
      if (kind=="technical") meta$selection <- "main"
      ids <- positions[choice$index]
      n <- choice$counts
      rows[[paste(chr,label)]] <- data.frame(kind,meta,positions=signature(ids),bodies=signature(n$bodies),
             cores=signature(n$cores),flanks=signature(n$flanks),n=length(ids),pairs=n$pairs)
    }
  }
  tested <- do.call(rbind,rows)
  write_precise(tested,paste0("verification/external/76_",kind,"_members.tsv"))
  compare_tables(tested,original[original$kind==kind, ],paste(kind,"memberships"),
                 c("control","chrom","mode","layer","support","selection"))
}
