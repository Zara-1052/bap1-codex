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
source("verification/chromatin/four_marks.R")
# The original console probe predates the nullable output table.
# Keep its ordered variable list, data types and absence counts.
receipt <- readLines("../investigations/polycomb/logs/methyl_export_probe.log")
start <- grep("^row +int64$",receipt)
end <- grep("^window_ctrl +float64$",receipt)
d <- new("input_fields.tsv")
x <- fread(text=paste(receipt[start:end],collapse="\n"),sep=" ",header=FALSE,col.names=c("field","source"))
stopifnot(identical(d$field,x$field),nrow(d)==507L)
missing <- fread(text=paste(receipt[(end+2L):(grep("^ +landmark +chrom +center",receipt)-1L)],collapse="\n"),
           sep=" ",header=FALSE,col.names=c("field","missing"))
compare_tables("29mr11_missing",d[missing>0,.(field,missing)],missing,"field")
d[,original_type:=x$source]
print(d[,.N,by=.(original_type,storage)])
write_precise(d,file.path(proof,"29mr11_types.tsv"))
expected <- paste0("(",gsub(" x ",", ",new("input_arrays.tsv")$shape,fixed=TRUE),")",collapse=" ")
stopifnot(expected==receipt[end+1L])
for (label in c("early","adult")) {
  line <- receipt[startsWith(receipt,paste0(label," ['key'"))]
  ids <- new("response_order.tsv")[assay==label,key]
  stopifnot(length(line)==1L,grepl(paste0("['",paste(ids,collapse="', '"),"'] (4752, 8)"),line,fixed=TRUE))
}
keys <- c("population","measurement","scale","selection","contrast")
metrics <- c("estimate","low","high","deviation")
mr_check("29mr08_labels","methyl_validation.tsv",keys,metrics,thresholds=mr_zero(metrics[1:3]),tol=1e-9)
folder <- file.path(replay,"labels")
compare_tables("29mr08_replay",record(folder,"methyl_validation.tsv"),old("methyl_validation.tsv"),keys,
              metrics,1e-12)
alt <- new("valid_label_effects.tsv.gz")
assignments <- readRDS(file.path(out,"valid_label_sets.rds"))
requests <- new("methyl_validation.tsv")
trials <- lapply(seq_len(nrow(requests)),function(i) {
  key <- requests[i,..keys]
  id <- paste(key,collapse="_")
  source <- readRDS(file.path(folder,paste0(id,".rds")))
  test <- alt[key,on=keys[1:4]]
  labels <- assignments[[paste(key$population,key$measurement)]]
  stopifnot(identical(colnames(labels),as.character(source$meta$sample)),all(labels==source$perm))
  errors <- abs(test[[key$contrast]]-source$alt)
  stopifnot(length(errors)==24L,all(errors<1e-9))
  cbind(key,n=length(errors),max_error=max(errors))
})
all <- rbindlist(trials)
print(all[,.(sets=.N,permutations=sum(n),worst=max(max_error))])
write_precise(all,file.path(proof,"29mr08_by_labeling.tsv"))
for (population in c("main","genes")) {
  design <- readRDS(file.path(out,paste0("assays_",population,".rds")))
  key <- design$key
  # Independent GRanges overlap and unique bin membership.
  ranges <- GenomicRanges::GRanges(key$chrom,IRanges::IRanges(key$start+1L,key$end))
  count <- GenomicRanges::countOverlaps(ranges,ranges)-1L
  unit <- paste(key$chrom,key$center%/%25000L)
  stopifnot(all(count==key$overlaps),all(as.integer(table(unit)[unit])==key$bin_size))
  name <- paste0("methyl_occurrence_",population,"_illustration.tsv")
  fields <- c("me1_chosen","me1_check","k36_chosen","k36_check","H3K27me3",
              if (population=="genes") "RNA_change")
  mr_check(paste0("29mr09_",population),name,"landmark",fields,tol=1e-9,rel=0)
}
mr_check("29mr09_rates","methyl_occurrence_frequencies.tsv",c("population","choice","arm","outcome"),
    exact=c("n_positions","n_events"),tol=1e-9,rel=1e-10)
mr_check("29mr09_comparisons","methyl_occurrence_comparisons.tsv",c("population","choice","first","other","outcome"),
    exact="zero_denominators",tol=1e-9,rel=1e-10)
mr_check("29mr10_references","methyl_mask_adult_estimates.tsv",c("regions","scale","contrast","reference","age"),
   exact="df",thresholds=mr_zero(c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high")))
stopifnot(nrow(new("missing_references.tsv"))==3L)
cat("Verified all assignments, event supports and paired adult readouts.\n")
