source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_polycomb/tables/bam"
# Every mate field, depth, probe size, input hash and role must
# agree. For correlations of 40562 observations allow 2e-12
# for summation order on binary32 logged plotted scores.
if (Sys.getenv("BAP1_VERIFY_BAM")=="1") {
  compare_tables("29a5_bam",new("bam_verified.tsv"),old("bam_verified.tsv"),"sample")
  counts <- new("probe_counts.tsv")
  expected <- old("bam_verified.tsv")
  stopifnot(nrow(counts)==304L,all(counts$fields==4L),all(counts[,sum(rows),by=sample][
     match(expected$sample,sample),V1]==expected$n_check))
  print(counts[,.(probes=.N,pairs=sum(rows))])
}
fresh <- new("fragment_identity.tsv")
for (k in c("early","ring","me1","ac","k4","adult","adult_partial")) {
  old_label <- if (k=="k4") "k4_partial" else k
  d <- if (k=="adult_partial") new("fragment_identity_adult_partial.tsv") else fresh[assay==k,!"assay"]
  expected <- old(paste0("fragment_identity_",old_label,".tsv"))
  compare_tables(paste0("29a6_",k),d,expected,c("key","track"),c("rho","log_pearson"),atol=2e-12)
  stopifnot(all(d[order(-rho),.SD[1],by=key][order(key)]$track==
                expected[order(-rho),.SD[1],by=key][order(key)]$track))
}
depth <- record("29_coding/tables","fragment_depth_adult.tsv")
first <- old("fragment_depth_adult_partial.tsv")
d <- depth[match(first$key,key)]
d[,source:=sha256]
fields <- setdiff(names(first),c("sha256","code"))
compare_tables("29a6_partial_depth",d[,..fields],first[,..fields],"key")
cat("All supplied depth and count versus track identity checks agree.\n")
