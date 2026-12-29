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

source("shared/formats.R")
em <- "../investigations/em_strands/results"
d <- fresh("affine_inputs.tsv")
old <- read_tsv(em,"sides.tsv.gz")[row %in% d$row]
keys <- c("rule","method","group","measure")
quant <- setdiff(names(d),c(keys,"row"))
# 57i compared the source calculations to 1e-9 points. Allow the
# same bound and 5.1e-12 relative for the 12-digit text inputs.
compare_tables("54b06_inputs",d,old,keys,quant,1e-9,5.1e-12)
p <- fresh("affine_support.tsv")
src <- read_tsv(em,"sides_observed.tsv.gz")
src <- src[rule %in% p$rule & group %in% p$group & method=="strong"]
compare_tables("54b06_support",p,src[,names(p),with=FALSE],c("screen","pair","rule","group"),
               c("ctrl_high","ctrl_low","mut_high","mut_low"),1e-9,5.1e-12)
# No text rounding in the omission arrays. All 4 individual pairs plus
# the ratio of their means, once on full data and once for each omission.
a <- read_npz(file.path(reference,"affine_all.npz"))
expected <- rbindlist(lapply(names(a),function(k) {
  parts <- strsplit(k,"|",fixed=TRUE)[[1]]
  data.table(rule=parts[1],measure=parts[2],pair=rep(c("M1","M2","F1","F2","pooled"),20L),
             omission=rep(c("full",paste0("chr",1:19)),each=5L),value=c(a[[k]]))
}))
compare_tables("54b06_omissions",fresh("affine_omissions.tsv"),expected,
       c("rule","measure","pair","omission"),"value",1e-9,thresholds=list(value=c(0,1)))
result <- fresh("affine.tsv")
truth <- replayed("affine.full.tsv")
num <- c("pooled","chr_lo","chr_hi","M1","M2","F1","F2")
compare_tables("54b06_intervals",result,truth,c("rule","measure"),num,1e-9,
       thresholds=setNames(rep(list(c(0,1)),length(num)),num))
stopifnot(identical(readLines(file.path(reference,"affine.tsv")),historical_log("affine.tsv")))
# Initial translation used R sd() with denominator 18. Save its effect.
first <- read_tsv("verification/chromatin/54b_affine_first","affine.tsv")
diff <- merge(result,first,by=c("rule","measure"),suffixes=c("","_initial"))
change <- diff[,.(rule,measure,width=chr_hi-chr_lo,initial=chr_hi_initial-chr_lo_initial,
     lower_change=chr_lo-chr_lo_initial,upper_change=chr_hi-chr_hi_initial)]
stopifnot(max(abs(change$initial/change$width-sqrt(19/18)))<1e-12,
          identical(first$pooled,result$pooled))
write_precise(change,file.path(checks,"54b06_translation_change.tsv"))
print(result[rule=="all3"])
