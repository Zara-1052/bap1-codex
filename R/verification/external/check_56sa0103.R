# Rscript verification/external/check_56sa0103.R
# Compare both independent extractions for all four donors.
# Raw record order, integer counts, masks, coordinates, screen and
# shift labels are exact. Only cycle percentages need a 1e-12
# allowance for division and decimal serialization.
source("verification/core/compare.R")
source("56_strand_audit/audit_inputs.R")
study <- "../reviews/strand_audit"
archive <- file.path(study,"results")
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/strand_audit")
ev <- list(compare_tables(file.path(strand_tables,"counts.tsv"),file.path(archive,"counts.tsv"),"counts"),
        compare_tables(file.path(strand_tables,"cycles.tsv"),file.path(archive,"cycles.tsv"),"cycles",
             c("mouse","mate","context","range"),"pct",1e-12))
cycle_log <- readLines(file.path(study,"logs/cycles.log"))
source <- read_tsv(file.path(strand_tables,"cycle_inputs.tsv"))
stopifnot(all(vapply(source$sha256,function(h) any(grepl(h,cycle_log,fixed=TRUE)),TRUE)),
  any(grepl(file_sha(file.path(bismark,"summary/bismark_summary_report.txt")),cycle_log,fixed=TRUE)))
lines <- grep(" CpG percent all, central ",cycle_log,value=TRUE)
refs <- read.table(text=lines)
ev$totals <- compare_tables(file.path(strand_tables,"all_cycles.tsv"),
         data.frame(sample=refs$V1,all=refs$V6,central=refs$V7),"all_cycles","sample",c("all","central"),1e-12)
collect <- readLines(file.path(study,"logs/collect.log"))
libraries <- read_tsv(file.path(strand_tables,"raw_libraries.tsv"))
for (j in 1:4) {
  x <- libraries[j,]
  stopifnot(any(grepl(x$sha256,collect,fixed=TRUE)),any(grepl(paste(x$sample,"autosomal records",x$autosomal),collect,fixed=TRUE)))
}
records <- list()
for (chr in autosomes) {
  a <- read_strands(chr)
  b <- read_npz(file.path(cache,paste0(chr,".npz")))
  names(a)[names(a)=="repeat_flag"] <- "repeat"
  stopifnot(setequal(names(a),names(b)))
  for (sample in donors) {
    raw <- readRDS(source_record(sample,chr))
    orig <- read_npz(file.path(cache,paste(chr,sample,"npz",sep=".")))
    stopifnot(nrow(raw)==length(orig$pos),all(raw$pos==orig$pos),all(raw$m==orig$m),all(raw$u==orig$u))
    # Bridge to the independent 56d method, which stores the
    # numerator and total in place of the unmodified count.
    records[[paste(chr,sample)]] <- data.frame(chr,field=sample,n=3*nrow(raw),changed=0,first=NA_integer_)
  }
  for (field in names(b)) {
    left <- a[[field]]
    right <- b[[field]]
    stopifnot(length(left)==length(right),identical(dim(left),dim(right)),!anyNA(left),!anyNA(right))
    changes <- which(left!=right)
    records[[paste(chr,field)]] <- data.frame(chr,field,n=length(left),changed=length(changes),first=changes[1])
  }
  cat(chr,length(a$pos),"eligible dyads checked\n")
}
rows <- dplyr::bind_rows(records)
print(aggregate(cbind(n,changed)~field,rows,sum))
write_precise(rows,"verification/external/56sa_arrays.tsv")
save_comparison(dplyr::bind_rows(ev),"verification/external/56sa0103.tsv")
stopifnot(sum(rows$changed)==0)
# Compare all restored rows with the earlier R reader without
# resampling any coverage or assuming a common reference order.
for (sample in donors) {
  prior <- readRDS(file.path("56_direction",paste0(sample,".rds")))
  for (chr in autosomes) {
    x <- read_strands(chr)
    i <- match(x$pos,read_words(chr)$pos)
    stopifnot(!anyNA(i),nrow(prior[[chr]])==length(read_words(chr)$pos))
    v <- prior[[chr]][i,,]
    stopifnot(all(v[,,"m"]==x$counts[,sample,,"m"]),
              all(v[,,"n"]==x$counts[,sample,,"m"]+x$counts[,sample,,"u"]))
  }
  cat(sample,"56d independently decoded counts agree\n")
}
