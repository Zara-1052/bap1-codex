# Rscript verification/external/check_59dn08.R
source("59_cerebellar_dnmt/sparse_coefficients.R")
source("verification/external/cerebellar_checks.R")
sites <- readRDS(file.path(dnmt_tables,"allocation_sites.rds"))
records <- list()
for (chr in autosomes) {
  d <- dnmt_panel(chr)
  for (name in names(sites[[chr]])) {
    fields <- strsplit(name," ",fixed=TRUE)[[1]]
    i <- sites[[chr]][[name]]
    count <- d$g[i,fields[2],,"m",drop=FALSE]
    dim(count) <- c(length(i),2L)
    records[[length(records)+1L]] <- data.frame(chrom=chr,sample=fields[2],group=fields[1],
                   screen=as.integer(fields[3]),n=length(i),sha=direction_hash(i-1L,d$code[i],count))
  }
}
checks <- list()
checks$sites <- compare_tables(do.call(rbind,records),read_tsv(file.path(recovery,"conditional/sites.tsv")),
            "unit-pair placement and counts",c("chrom","group","sample","screen"))
checks$counts <- dnmt_file("allocation_counts","conditional",c("group","sample","screen"),character())
# Both binomial GLMs require a score residual <1e-6. Use 1e-7 for
# reported coefficients including 19-deletion intervals as in 56pi07.
checks$fits <- dnmt_file("allocation","conditional",c("group","sample","metric"),
   c("value","lo","hi","se","screen_min","screen_max"),1e-7,signs=c("value","lo","hi"))
save_comparison(do.call(rbind,checks),"verification/external/59dn08.tsv")
