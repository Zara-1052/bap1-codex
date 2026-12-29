source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_shipman/tables"
archive <- file.path(retained,"assay_controls")

# The independently parsed workbooks and sample titles should agree
# exactly up to 1e-12 absolute on decimal Excel measurement fields.
# Float32 means are decoded exactly, double GC fractions to 1e-15,
# and all mask and support decisions exactly.
manifest <- new("study_files.tsv")
log <- readLines("../investigations/polycomb/logs/shipman_sources.log",warn=FALSE)
stopifnot(all(manifest$sha256[1:3] %in% sub(" .*","",log)))
m <- new("shipman_sources.tsv")
observe <- grep("_(MS|Rx)$",names(m),value=TRUE)
compare_tables("29sh_sources",m,old("shipman_sources.tsv"),"gsm",observe,1e-12)
d <- new("tracks.tsv")
f <- old("shipman_all_tracks.tsv")
pilot <- old("shipman_pilot_tracks.tsv")
stopifnot(pilot$gsm==d$gsm[1L],all(f$direct_checks==95L))
source <- c("gsm","url","bytes","sha256","n","tested","median","q99","saved_sha")
# Check decimal serializations to relative 1e-14 on binary32 fields.
# Also compare binary32 representations against the source receipts.
compare_tables("29sh_tracks",d[,..source],f[,..source],"gsm",c("median","q99"),0,1e-14)
compare_tables("29sh_pilot",d[1L,..source],pilot[,..source],"gsm",c("median","q99"),0,1e-14)
for (i in seq_len(nrow(d))) {
  proof <- jsonlite::fromJSON(file.path(archive,paste0(d$gsm[i],".json")))
  stopifnot(proof$direct_checks==95L,proof$error==f[gsm==d$gsm[i],error] ||
               abs(proof$error-f[gsm==d$gsm[i],error])<1e-20)
}
probes <- new("probes.tsv.gz")
stopifnot(!anyDuplicated(probes,by=c("gsm","chrom","start")),
          all(probes[,.N,by=.(gsm,chrom)]$N==5L),
          all(is.finite(probes$direct)==probes$source_present))
cat(sum(!probes$source_present),"planned probe values require original BigWigs.\n")
print(d[q99!=double_q99,.(gsm,q99,double_q99)])
table <- readRDS(file.path(out,"deposited.rds"))
x <- table$grid
prior <- as.data.table(read_parquet(file.path(archive,"regions.parquet")))
track <- colnames(table$cpm)
stopifnot(identical(track,m$gsm),all(colnames(table$cpm) %in% names(prior)))
metadata <- setdiff(names(prior),track)
compare_tables("29sh_grid",x[,..metadata],prior[,..metadata],c("chrom","start","end"),c("gc","n_ratio"),1e-15)
stopifnot(all(x$chrom==prior$chrom & x$start==prior$start))
signals <- rbindlist(lapply(track,function(id) {
  u <- table$cpm[,id]
  v <- prior[[id]]
  data.table(gsm=id,windows=length(v),missing=sum(is.na(v)),changed_missing=sum(is.na(u)!=is.na(v)),
    different=sum(u!=v,na.rm=TRUE),max_abs=max(abs(u-v),na.rm=TRUE))
}))
write_precise(signals,"verification/chromatin/fields/29sh_profiles.tsv")
print(signals[,.(cells=sum(windows),different=sum(different),max_abs=max(max_abs))])
stopifnot(all(signals$different==0),all(signals$changed_missing==0))
cat(nrow(x),"coordinates and",sum(x$valid),"retained windows independently reconstructed.\n")
