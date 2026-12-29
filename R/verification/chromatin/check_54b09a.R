source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

# The full 54e counts, means and splits were independently compared in
# verification/external/54e0107.tsv. Check the derived printed quantities.
rates <- historical_log("tet_rates.log")
qc <- historical_log("tet_residual.log")
d <- fresh("tet_depth.tsv")
stats <- grep("per-hexamer library depth",rates)
stopifnot(length(stats)==8L)
reported <- rbindlist(lapply(stats,function(i) {
  l <- strsplit(rates[i]," ")[[1]]
  scope <- rates[if (l[1]=="WGBS") i-1L else i-2L]
  values <- as.numeric(tail(l,3L))
  data.table(scope,assay=l[1],minimum=values[1],median=values[2],maximum=values[3])
}))
compare_tables("54b09a_depth",d[,names(reported),with=FALSE],reported,c("scope","assay"))
for (i in seq_len(nrow(d))) {
  total <- sprintf("'%s': %d",d$scope[i],d$total[i])
  stopifnot(any(grepl(total,qc[startsWith(qc,d$assay[i])],fixed=TRUE)))
}
q <- fresh("tet_eligibility.tsv")
v <- read.table(text=grep("^(False|True) +[0-9]",qc,value=TRUE),col.names=names(q))
v$assay <- ifelse(v$assay=="True","ACE","WGBS")
compare_tables("54b09a_eligibility",q,v,"assay")
r <- fresh("tet_repeats.tsv")
i <- grep("^scope +assay +$",rates)
lines <- rates[i+1:8]
stopifnot(length(lines)==8L)
rows <- lapply(strsplit(trimws(lines)," +"),function(x) as.numeric(tail(x,6)))
values <- as.data.table(do.call(rbind,rows))
vars <- c("r_min","r_median","r_max","rc_cosine_min","rc_cosine_median","rc_cosine_max")
setnames(values,vars)
values[,scope:=rep(sub(" .*","",lines[seq(1,7,2)]),each=2)]
values[,assay:=rep(c("ACE","WGBS"),4)]
compare_printed("54b09a_repeats",r[,names(values),with=FALSE],values,c("scope","assay"),"%.6f")
# Use the exact rate inputs to check the intervals and all 216 pairs.
original <- prior("rates/quartets.tsv")[libraries!="mean" & quartet!="all"]
original[,extra_pp:=mean_pp_h*12]
quant <- c("mean_pp_h","median_pp_h","min_pp_h","max_pp_h","extra_pp")
compare_tables("54b09a_replicates",fresh("tet_replicates.tsv"),original,
    c("scope","assay","quartet","libraries"),quant,6.01e-11,thresholds=list(extra_pp=0))
printed <- fresh("tet_core_changes.tsv")[scope=="expanded_nonCGI"]
md <- historical_log("tet.md")
for (core in printed[,unique(quartet)]) {
  line <- grep(paste0("^\\| ",core),md,value=TRUE)
  values <- trimws(strsplit(line,"|",fixed=TRUE)[[1]])[3:6]
  pair <- printed[quartet==core][match(c("WGBS","ACE"),assay)]
  expected <- c(sprintf("%+.2f",pair$extra_pp[1]),paste0(pair$positive[1],"/16"),
                sprintf("%+.2f",pair$extra_pp[2]),paste0(pair$positive[2],"/16"))
  stopifnot(identical(chartr("−","-",gsub("*","",values,fixed=TRUE)),expected))
}
print(printed)
cat("All coverage distributions, exclusion counts, shared-library pairs and published core cells agree.\n")
