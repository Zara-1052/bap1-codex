# verification/chromatin/check_28y.R
# Exact labels and count fields. Preserve original six and five
# significant digits for the mouse estimate and date effects.
# Working directory: research/R
# Rscript verification/chromatin/check_28y.R

source("verification/chromatin/compare_printed.R")
out <- "28_spike/tables/recount"
archive <- "../reviews/opus_audit/code_delegates_2/results"
read <- function(name) fread(file.path(out,paste0(name,".tsv")),na.strings="NA")
old <- function(name) fread(file.path(archive,paste0(name,".tsv")),na.strings=c("","NA"))
libraries <- read("spike_recount_libraries")
compare_printed("28_recount_libraries",libraries[,!"unbridged"],old("spike_recount_libraries"),
               "library","%.6g","mouse")
dates <- read("spike_recount_date_differences")
compare_printed("28_recount_dates",dates[variant!="unbridged"],old("spike_recount_date_differences"),
               c("mark","date","variant"),"%.5g","diff")
for (file in c("spike_recount_species","spike_recount_junctions")) {
  current <- read(file)
  compare_tables(paste0("28_",file),current,old(file),intersect(names(current),c("library","species")))
}
query <- read("query_checks")
print(query[,lapply(.SD,sum),.SDcols=names(query)[-1L]])
stopifnot(all(query$candidate_mismatches==0L),all(query$mask_mismatches==0L))
effect <- read("filter_effects")
print(effect[variant=="unbridged",.(shift=mean(delta),largest=max(abs(delta))),by=mark])
print(libraries[,.(pairs=sum(primary),extra=sum(unbridged-primary)),by=mark])
cat("All original count variants, species assignments and vector counts agree.\n")
