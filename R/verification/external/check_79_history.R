# Rscript verification/external/check_79_history.R
# Only the displayed digits survive for the two early agreement summaries,
# first P12 diagnostics and the initial portable check. Compare at the
# displayed precision and keep the original and regenerated values.
source("verification/core/compare.R")
source("shared/precision.R")
old <- "../reviews/audit_primary"
current <- "79_same_sites/tables"
tests <- list()
compare_display <- function(fresh,archived,keys,name,digits) {
  key <- function(x) do.call(paste,x[keys])
  i <- match(key(archived),key(fresh))
  stopifnot(!anyNA(i),!anyDuplicated(i))
  actual <- fresh[i,names(archived)]
  fields <- setdiff(names(archived),keys)
  actual[fields] <- lapply(actual[fields],round,digits=digits)
  compare_tables(actual,archived,name,keys)
}
for (file in c("agreement_initial.log","agreement_contrast.log","agreement.log")) {
  x <- readLines(file.path(old,file))
  i <- grep("^ +depth +screen",x)
  j <- grep("^ +depth +metric",x)
  one <- read.table(text=x[i:(j-1L)],header=TRUE)
  two <- read.table(text=x[j:length(x)],header=TRUE)
  tests[[file]] <- compare_display(read_tsv(file.path(current,"agreement_sites.tsv")),
                                     one,c("depth","screen"),paste(file,"screens"),4L)
  tests[[paste(file,"summary")]] <- compare_display(read_tsv(file.path(current,"agreement.tsv")),
                                     two,c("depth","metric"),paste(file,"summaries"),4L)
}
for (file in c("transfer_initial.log","transfer.log")) {
  x <- readLines(file.path(old,file))
  i <- grep("^ +mode +arm +label +item",x)
  rows <- read.table(text=x[i:length(x)],header=TRUE)
  tests[[file]] <- compare_display(read_tsv(file.path(current,"transfer.tsv")),
                          rows,c("mode","arm","label","item"),file,3L)
}
# The early checker printed the same input list and numeric summaries
# but did not attest to each current source-level assertion.
x <- readLines("../logs/check_from_download.log")
manifest <- readLines("../verification/inputs.sha256")
stopifnot(identical(sub("^INPUT ([0-9a-f]+) ","\\1  ",grep("^INPUT ",x,value=TRUE)),manifest))
sources <- read_tsv(file.path(current,"local_sites.tsv"))
observed <- read_tsv(file.path(current,"local_estimates.tsv"))
q <- observed[observed$item=="total_adult", ]
terms <- c("total_adult","T_d_mean","EM_d_mean","T_d_slope","EM_d_slope")
present <- t(vapply(seq_len(nrow(q)),function(i) {
  d <- observed[observed$arm==q$arm[i] & observed$mode==q$mode[i], ]
  d$value[match(terms,d$item)]
},numeric(length(terms))))
values <- function(line) {
  m <- gregexpr("-?[0-9]+[.]?[0-9]*",line)
  as.numeric(unlist(regmatches(line,m)))
}
reported <- t(vapply(seq_len(nrow(q)),function(i) {
  line <- grep(paste0("^",q$mode[i]," ",q$arm[i]," adult total "),x,value=TRUE)
  values(line)
},numeric(length(terms))))
stopifnot(all(round(present,4)==reported))
slopes <- values(grep("^Normal gains, adult",x,value=TRUE))
stopifnot(all(tail(slopes,4)==round(unlist(sources[sources$effect=="adult",c("T","M","H","EM")]),4L)),
   all(values(grep("^Strong sequence preference",x,value=TRUE))==round(sources$gap[3:4],4L)))
colnames(present) <- terms
write_precise(data.frame(q[c("arm","mode")],present),"verification/external/79_early_values.tsv")
save_comparison(do.call(rbind,tests),"verification/external/79_history.tsv")
