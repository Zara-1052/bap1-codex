# Rscript verification/external/check_75a.R
# Exact ordered little-endian int32 identities of common dyads, the
# two orientation flags, coverage and retained Cs for all run policies.
source("verification/core/compare.R")
source("75_shared_regions/comparable_dyads.R")
source("shared/precision.R")
folder <- "verification/external"
signature <- function(y) digest::digest(writeBin(as.integer(y),raw(),size=4L,endian="little"),
                                        algo="sha256",serialize=FALSE)
rows <- list()
for (chr in chromosomes) {
  d <- measured(chr)
  a <- signature(d$pos)
  b <- signature(t(d$measured))
  for (j in seq_along(pc_runs)) for (mode in c("r1","r2","r1_allpaired")) {
    rows[[paste(chr,j,mode)]] <- data.frame(chrom=chr,mode,run=pc_runs[j],positions=a,strands=b,
                 totals=signature(d[[mode]]$n[,j]),C=signature(d[[mode]]$C[,j]))
  }
}
data <- do.call(rbind,rows)
write_precise(data,file.path(folder,"75a_hashes.tsv"))
result <- compare_tables(data,file.path(folder,"iterations/75/strand_keys.tsv"),
                         "shared positions and counts",c("chrom","mode","run"))
save_comparison(result,file.path(folder,"75a.tsv"))
