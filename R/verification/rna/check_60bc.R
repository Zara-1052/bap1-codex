# From research/R in mariner_env run   Rscript verification/rna/check_60bc.R
source("verification/rna/check_table.R")
source("60_composition/atlas.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
measurements <- read.delim(file.path(out,"raw_cell_totals.tsv"),check.names = FALSE)
original <- read.delim(file.path(ref,"reference_provenance.tsv"))
first <- original[match(measurements$acc,original$acc),names(measurements)]
check <- rbind(compare_sheet(measurements,first,"raw_totals"),
    compare_sheet(file.path(out,"parser_audit.tsv"),file.path(ref,"parser_audit.tsv"),"parser",c("acc","chrom","ctx")))
# Decode all 10 bytes per compact binary record into the five measured fields.
# Compare both the C++ product and its deposited Parquet representation to
# the new R read of the unmodified ALLC. No stored counts feed the calculation.
binary_check <- function(sites,path) {
  handle <- file(path,"rb")
  on.exit(close(handle))
  stopifnot(file.size(path) == 10*nrow(sites))
  for (start in seq.int(1L,nrow(sites),by = 250000L)) {
    i <- start:min(start+249999L,nrow(sites))
    raw <- matrix(readBin(handle,what = "raw",n = length(i)*10L),nrow = 10L)
    byte <- function(k) as.integer(raw[k, ])
    prior <- data.frame(pos = byte(1)+256*byte(2)+65536*byte(3)+16777216*byte(4),ch = byte(5),ctx = byte(6),
                         met = byte(7)+256*byte(8),cov = byte(9)+256*byte(10))
    bad <- which(as.matrix(prior) != as.matrix(sites[i, ]),arr.ind = TRUE)
    if (nrow(bad)) {print(bad[1, ]);stop(path," at input row ",i[bad[1,1]])}
  }
}
results <- list()
for (id in measurements$acc) {
  sites <- readRDS(cell_path(id))$sites
  binary_check(sites,file.path(raw_allc,paste0(id,".bin")))
  stored <- read_parquet(file.path(retained_allc,paste0(id,".parquet")))
  stopifnot(identical(names(stored),names(sites)),nrow(stored) == nrow(sites))
  errors <- vapply(names(sites),function(k) sum(stored[[k]] != sites[[k]]),integer(1))
  results[[id]] <- data.frame(acc = id,rows = nrow(sites),binary_errors = 0L,as.list(errors))
  cat(id,nrow(sites),"rows compared to both retained products\n")
}
rows <- do.call(rbind,results)
write.table(rows,"verification/rna/60b_binary.tsv",row.names = FALSE,quote = FALSE,sep = "\t")
stopifnot(all(rows[3:8] == 0))
write_checks(check,"verification/rna/60bc.tsv")
