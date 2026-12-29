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
out <- "29_specificity/tables"
source("29_specificity/reference_panels.R")
x <- new("quiet_rna_counts.tsv.gz")
compare_tables("29sp11_counts",x,old("quiet_rna_counts.tsv.gz"),c("sample","key"),"sf",1e-13)
compare_tables("29sp11_summary",new("quiet_rna_summary.tsv"),old("quiet_rna_summary.tsv"),c("filter","group"),
                 c("median","p90","max"),atol=1e-10)
compare_tables("29sp11_sites",new("quiet_rna_by_site.tsv.gz"),old("quiet_rna_by_site.tsv.gz"),"key",
       c("ctrl","mut","change"),atol=1e-10,thresholds=list(change=0))
bam <- fread("29_contacts/tables/zic_bam_sources.tsv")
for (id in unique(x$sample)) {
  path <- file.path(series_dir,paste0(id,"_window.parquet"))
  info <- jsonlite::fromJSON(file.path(series_dir,paste0(id,"_window.json")))
  check <- x[sample==id]
  digest <- digest::digest(paste(check$key,collapse="\n"),algo="sha256",serialize=FALSE)
  stopifnot(info$sample==id,digest==info$keys,info$bam_bytes==bam[sample==id,bytes],
     fingerprint(path)==info$output)
  original <- as.data.table(read_parquet(path))
  stopifnot(all(as.matrix(check[,names(original),with=FALSE])==as.matrix(original)))
}
filters <- list(strict_regions="key",strict_ratios=c("strict","cohort","mark","subset"),
   strict_correlations=c("strict","cohort","mark","K27"),strict_peaks=c("strict","gt","subset"),
   P21_gradients=c("strict","cohort","mark","decile"))
compare_tables("29sp12_files",new("specificity_peak_files.tsv"),old("specificity_peak_files.tsv"),c("gt","rep"))
for (type in names(filters)) {
  name <- paste0("specificity_",type,".tsv.gz")
  x <- new(name)
  y <- old(name)
  integer <- c("start","end","n","n_read_max","any","primary","unique","mapq30","spliced",
        "ctrl_peaks","mut_peaks","n_k36me3_summits","one","two","three","five","has_DBA","n_summits","decile")
  numeric <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],integer)
  compare_tables(paste0("29sp13_",type),x,y,filters[[type]],numeric,atol=1e-10,
                   thresholds=list(ratio_of_means=1,ratio_of_medians=1,rho=0,relative=1))
}
cat("All read filters, SEACR and DiffBind comparisons passed.\n")
