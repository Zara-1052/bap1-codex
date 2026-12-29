library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}
x <- read_results(out,"signatures.tsv")
y <- read_results(ref,"signatures.tsv")
compare_tables("24t_signatures",x,y,c("track","layer","path"),
               c("frac_on_0p01_grid","v_min","frac_integer_multiple_of_vmin","implied_N_if_RPKM"),
               atol=1e-14,rtol=1e-14,thresholds=list(frac_on_0p01_grid=.99,
                 frac_integer_multiple_of_vmin=c(.98,.99)))
grid <- read_results(out,"average_grid.tsv")
grid[,shown:=sprintf("%.3f",fraction)]
report <- grep("^[A-Za-z].*k1:",readLines(file.path(logs,"average_grid.log")),value=TRUE)
printed <- rbindlist(lapply(strsplit(report," "),function(v) {
  data.table(file=v[1L],k=as.integer(sub("^k([0-9]+):.*","\\1",v[-1L])),
             shown=sub("^k[0-9]+:","",v[-1L]))
}))
compare_tables("24t_needed_grid",grid[,.(file,k,shown)],printed,c("file","k"))
compare_tables("24t_proxy_identity",read_results(out,"proxy_identity.tsv"),
               read_results(ref,"proxy_identity.tsv"),c("proxy","candidate"),
               c("r","ratio_median","frac_within_1pct"),atol=1e-12,
               thresholds=list(r=c(0,.99),ratio_median=0,frac_within_1pct=.99))

