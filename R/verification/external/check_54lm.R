# Rscript verification/external/check_54lm.R
# Require exact denominators and decisions and no sign changes. Allow
# 1e-8 points for solved fits and t intervals. For products of many terms,
# retain the 53 window criteria of 1e-7 absolute and 1e-9 relative.
source("verification/core/compare.R")
source("shared/precision.R")
source("shared/formats.R")
tables <- "54_tissue/tables"
old <- "../investigations/sequence/results"
data.table::setDTthreads(1L)
read_release <- function(name,root=tables) read_tsv(file.path(root,name))
ev <- list()
file <- "strand_sources_all.tsv"
ev$source <- compare_tables(read_release(file),read_release(file,old),"source",c("chrom","run"))
raw <- read_release("genomic_strands_complete_sums.tsv.gz")
moments <- readRDS(file.path(tables,"genomic_moments.rds"))
matrix_checks <- list()
for (name in c("first","first_pair","complete")) {
  base <- paste0("genomic_strands_",name)
  file <- paste0(base,".tsv.gz")
  x <- read_release(file)
  y <- read_release(file,old)
  key <- c("run","rule","quantity")
  numbers <- c("value","lo","hi")
  ev[[name]] <- compare_tables(x,y,name,key,numbers,atol=1e-8)
  both <- merge(x,y,by=key)
  stopifnot(nrow(both)==nrow(x))
  for (v in numbers) stopifnot(all(sign(both[[paste0(v,".x")]])==sign(both[[paste0(v,".y")]])))
  tab <- read_release(paste0(base,"_sums.tsv.gz"),old)
  rows <- which(raw$run %in% x$run)
  ev[[base]] <- compare_tables(raw[rows, ],tab,base,NULL,c("sum_plus","sum_minus","high","low","dx"),1e-8,1e-12)
  z <- read_npz(file.path(old,paste0(base,".npz")))
  a <- aperm(simplify2array(moments[rows],higher=TRUE),c(3L,1L,2L))
  stopifnot(identical(dim(a),dim(z$moments)),all(dimnames(a)[[2]]==z$columns),
       all(dimnames(a)[[3]]==z$columns))
  diff <- abs(a-z$moments)
  bad <- diff>1e-7+1e-9*abs(z$moments)
  matrix_checks[[name]] <- data.frame(name,tab[c("chrom","run","rule")],entries=100L,
      changed=rowSums(diff!=0),failed=rowSums(bad),max_error=apply(diff,1L,max))
}
report <- do.call(rbind,matrix_checks)
write_precise(report,"verification/external/54lm_matrices.tsv")
print(aggregate(cbind(entries,failed)~name,report,sum))
print(head(report[order(-report$max_error), ]))
save_comparison(do.call(rbind,ev),"verification/external/54lm.tsv")
stopifnot(sum(report$failed)==0L)
