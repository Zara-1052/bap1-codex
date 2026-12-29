# Require every 24p membership, count and p99. The percentile is an
# interpolation between two adjacent ranks and the ratio is a quotient
# of float32 values. Allow 1e-13 in the two floating-point steps. Sums
# involve up to 54 million terms on 20 chromosomes. Nonnegative inputs,
# binary64 and different reduction trees permit relative 2e-12. Read the
# p99 fan-out checks separately from the total-signal checks.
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

groups <- list(own="sets",joint="sets_joint",proxy="sets_proxy")
catalog <- rbindlist(lapply(names(groups),function(k) {
  name <- paste0(groups[[k]],".tsv")
  read_results(out,name,chars=c("batch","batch_sensitivity","replicate"))[,membership:=k]
}))
catalog <- unique(catalog[,.(membership,set_id)])
requested <- Sys.getenv("BAP1_OFFSET_GROUPS")
if (nzchar(requested)) catalog <- catalog[set_id %in% strsplit(requested,",",fixed=TRUE)[[1L]]]
results <- list()
for (i in seq_len(nrow(catalog))) {
  id <- catalog$set_id[i]
  folder <- file.path(ref,groups[[catalog$membership[i]]])
  name <- paste0(id,".tsv")
  fields <- c("batch","batch_sensitivity")
  x <- read_results(file.path(out,"measurements"),name,chars=fields)
  y <- read_results(folder,name,chars=fields)
  key <- c("set_id","track","which")
  totals <- c("T_read","T_nonN","T_auto","T_read_nomask")
  discrete <- setdiff(names(y),totals)
  compare_tables(paste0("24r_",id),x[,..discrete],y[,..discrete],key,"p99_lab_rule",
                 atol=1e-13,rtol=1e-14)
  selected <- c(key,totals)
  compare_tables(paste0("24r_totals_",id),x[,..selected],y[,..selected],key,totals,rtol=2e-12)
  name <- paste0(id,".ratio.tsv")
  present <- file.exists(file.path(out,"measurements",name))
  stopifnot(present==file.exists(file.path(folder,name)))
  if (present) {
    compare_tables(paste0("24r_ratios_",id),read_results(file.path(out,"measurements"),name),
                   read_results(folder,name),c("set_id","track"),
                   c("ratio_median","ratio_p001","ratio_p999"),atol=1e-13,rtol=1e-14)
  }
  results[[id]] <- data.table(set_id=id,n=nrow(x),ratios=present)
}
print(rbindlist(results)[,.(sets=.N,tracks=sum(n),ratio_tables=sum(ratios))])

