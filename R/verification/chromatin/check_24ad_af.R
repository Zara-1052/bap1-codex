# All counts, site membership and directions are exact. The archived
# exports have five significant digits for Q1, five decimal places for
# the independent estimates and six significant digits for the difference
# diagnostics. Compare to the same precision in the three files.
library(data.table)
source("verification/chromatin/compare_printed.R")
source("shared/decimal_input.R")
source("shared/precision.R")
out <- "24_consumers/tables"
origin <- "../reviews/opus_audit/offset_consumers"
ref <- file.path(origin,"results")
proof <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
read_result <- function(folder,name,chars=character()) {
  table <- fread(file.path(folder,name),na.strings=c("NA",""),integer64="double",
                 colClasses=if (length(chars)) list(character=chars) else NULL)
  for (k in names(table)[vapply(table,is.character,TRUE)])
    set(table,i=which(table[[k]]==""),j=k,value=NA_character_)
  table
}

name <- "q1_ed9c.tsv"
key <- c("stage","mark","scale","direction")
compare_printed("24ad_response",read_result(out,name),read_result(ref,name),key,"%.5g",
      c("median_site_log2","signal_effect_log2","implied_offset","loss_minus_gain"))
for (f in c("v2_q1_agreement","v2_q1_ed9c","v6_q1_p12ub","v7_q1_fragments")) {
  name <- paste0(f,".tsv")
  x <- read_result(out,name)
  y <- read_result(proof,name)
  keys <- switch(f,v2_q1_agreement="track",v2_q1_ed9c=c("mark","scale","direction"),
                 v6_q1_p12ub=c("scale","direction"),v7_q1_fragments=c("mark","direction"))
  fmt <- if (f=="v2_q1_agreement") "%.6g" else "%.5f"
  compare_printed(paste0("24_",f),x,y,keys,fmt,exact=c("n","n_positive","n_negative","n_pairs"))
}
y <- read_result(proof,"v7_fragment_totals.tsv")
setnames(y,1L,"public_name")
compare_tables("24af_depth",read_result(out,"v7_fragment_totals.tsv"),y,"public_name")
object <- readRDS(file.path(out,"q1_fragment_counts.rds"))
records <- readLines(file.path(origin,"verify/logs/v7_q1_fragments.log"))
printed <- fread(text=paste(grep("^(H2AK119ub|H3K27ac)Late",records,value=TRUE),collapse="\n"),
                 header=FALSE,col.names=c("public_name","date","depth","hits"))
stopifnot(setequal(colnames(object$counts),printed$public_name),
          all(colSums(object$counts[,printed$public_name])==printed$hits))
labs <- read_result(out,"q1_membership.tsv.gz")
source <- fread("../investigations/nuclear/results/etv_ac_loci.tsv.gz")
source[,source_index:=.I-1L]
source <- source[autosomal==TRUE,names(labs),with=FALSE]
compare_tables("24ad_keys",labs,source,c("chrom","start","end","source_index"))
direct <- read_result(out,"q1_native_totals.tsv")
lines <- readLines(file.path(origin,"verify/logs/v6_q1_p12ub.log"))
p12 <- fread(text=paste(grep("^P12_ub_",lines,value=TRUE),collapse="\n"),header=FALSE,
             col.names=c("track","condition","batch","autosomal_total"))
compare_tables("24ae_P12",direct[startsWith(track,"P12_")],p12,"track","autosomal_total",rtol=2e-12)
cat("All direct and fragment measurements have the same interval keys and counts\n")

