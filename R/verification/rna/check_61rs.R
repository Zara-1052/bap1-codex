# From research/R in mariner_env   Rscript verification/rna/check_61rs.R
source("verification/rna/state_tables.R")
pd <- reticulate::import("pandas",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
qcut <- function(x,bins) {
  y <- pd$qcut(np$asarray(array(x)),as.integer(bins),labels=FALSE,duplicates="drop")
  array_from_file(y)
}
checks <- lapply(c("projection.tsv","projection_chromosomes.tsv.gz","projection_transfer.tsv",
                   "projection_calibrated.tsv"),check61,fitted=TRUE,
                 signed=c("total","in_span","residual","fraction","control_fraction","chr_lo","chr_hi"))
x <- read61("elements.parquet",archived61)
p <- read61("panels.parquet",archived61)
counts <- readRDS("42_lineage/tables/counts.rds")
states <- read61("states.tsv",archived61)
mature <- rowSums(counts[x$order+1L,states$key_id[states$state=="P63mat"]])
mature <- mature/mean(mature[x$clear & x$away])
groups <- list(whole=which(x$clear),away=which(x$clear & x$away),
               proximal_to_targets=which(x$clear & !x$away),distal=which(x$clear & x$primary))
computed <- read61("projection_strata.rds")
for (key in names(groups)) {
  i <- groups[[key]]
  fifth <- qcut(mature[i],5L)
  fourth <- qcut(x$gc[i],4L)
  near <- x$tss_distance[i]<=2000L
  expected <- data.frame(id=i-1L,quintile=fifth,quartile=fourth,proximal=near,
                         stratum=fifth+5*fourth+20*near)
  checks[[key]] <- check61(paste0("strata_",key),computed[[key]],expected)
}
write_checks(do.call(rbind,checks),"verification/rna/61rs.tsv")
