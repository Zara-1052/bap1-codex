# Rscript verification/external/check_57s.R
source("verification/external/em_tests.R")
em_tables <- "57_em/historical/orientation"
key <- c("case","other","model","arm")
# Weighted means and normal equations use the same QR identity as
# balance.py. Allow 1e-8 points, ten times tighter than the QR check.
# Exact 8-mer matching forces the weighted mean |A| difference toward
# zero and a shared assay restriction forces the coverage difference to
# zero. Inspect last-place signs independently of interval decisions.
tests <- list(
 em_test("balance_screens","balance",c("screen","test_batch",key),1e-8),
 em_test("balance","balance",c(key,"endpoint"),1e-8,directions=c("lo","hi")))
new <- read_tsv(file.path(em_tables,"balance.tsv.gz"))
old <- read_parquet(file.path(em_iterations,"balance/balance.parquet"))
ids <- c(key,"endpoint")
name <- function(x) do.call(paste,x[ids])
old <- old[match(name(new),name(old)),]
changes <- dplyr::bind_rows(lapply(c("value","lo","hi","smallest","largest"),function(field) {
  k <- which(sign(new[[field]])!=sign(old[[field]]))
  if (!length(k)) return(NULL)
  data.frame(new[k,ids],field,actual=new[[field]][k],reference=old[[field]][k])
}))
write_precise(changes,"verification/external/57s_signs.tsv")
if (nrow(changes)) {
  print(table(changes$endpoint,changes$field))
  stopifnot(all(changes$arm=="difference"),all(changes$endpoint %in% c("strength","common_mask")),
            max(abs(changes$actual),abs(changes$reference))<1e-10)
}
save_comparison(do.call(rbind,tests),"verification/external/57s.tsv")
