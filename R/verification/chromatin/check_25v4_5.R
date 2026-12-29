# Rscript verification/chromatin/check_25v4_5.R from research/R
# Preserve the same significant-digit boundaries as check_25cef.R and
# check_25gh.R. All rounded values, discrete fields, zeros and missing
# estimates must agree exactly. No numeric tolerance is needed.
source("verification/chromatin/compare_printed.R")
source("25_assays/excess_share.R")
history <- "verification/chromatin/history"
saved <- file.path(history,"check_assays")
dir.create(saved,showWarnings=FALSE)
out <- "25_assays/tables"
earlier <- file.path(out,"revisions/first_reports")
current <- "../investigations/ub_composition/other_assays/results"
editions <- c("first_assays","early_pairs","all_pairs")
files <- fread(file.path(history,"receipts.tsv"))[group %in% editions & endsWith(copy,".tsv")]
files[,table:=sub("[.]tsv$","",basename(copy))]
check <- function(x) digest::digest(file=x,algo="sha256")
stopifnot(nrow(files)==43L,all(files$sha256==vapply(file.path(history,files$copy),check,"")))
unchanged <- files[same_as_current==TRUE]
stopifnot(all(unchanged$sha256==vapply(file.path("..",unchanged$source),check,"")))
files[,comparison:=ifelse(same_as_current,"identical to current source bytes",NA_character_)]
cat(nrow(unchanged),"repeated inputs equal to the current source tables\n")

# 1. All original sample or pair rows in the two provisional cohorts ----
read_table <- function(file) fread(file,na.strings=c("NA",""),integer64="double")
for (edition in c("first_assays","early_pairs")) {
  old <- file.path(history,edition)
  for (tag in c("library_shares","library_enrichment","unit_effects","mean_effects")) {
    name <- paste0(tag,".tsv")
    x <- fread(file.path(out,"share",name),colClasses="character")
    x <- x[definition=="historical" & route=="pairs" & assay %in% c("H3K27me3_P12","RING1B_adult",
                    if (edition=="early_pairs") "H2AK119ub_P12")]
    if (tag=="mean_effects") x <- x[cohort=="all"]
    y <- fread(file.path(old,name),colClasses="character")
    x <- x[,names(y),with=FALSE]
    ids <- intersect(names(y),c("assay","route","sample","genotype","date","pair","dedup","unit_type","unit"))
    values <- setdiff(names(y),ids)
    x[,(values):=lapply(.SD,as.numeric),.SDcols=values]
    y[,(values):=lapply(.SD,as.numeric),.SDcols=values]
    discrete <- grep("^n_|^readable_total|__n_neg$",values,value=TRUE)
    label <- paste0("25v4_",edition,"_",tag)
    compare_printed(label,x,y,ids,"%.6g",exact=discrete)
    files[group==edition & table==tag,comparison:=label]
  }
  label <- paste0("25v4_",edition,"_snr")
  compare_printed(label,read_table(file.path(earlier,"first_diagnostic.tsv")),
                  file.path(old,"snr_diagnostic.tsv"),c("assay","unit_type","unit"),"%.5g",
                  exact=c("n_ctrl","n_mut"))
  files[group==edition & table=="snr_diagnostic",comparison:=label]
}

# 2. One adult H3K27me3 library had no corresponding mutant when Hox was
# tabulated. It is present only in the library table, not the pair table.
old <- file.path(history,"early_pairs")
x <- read_table(file.path(earlier,"early_hox_libraries.tsv"))
compare_printed("25v4_hox_libraries",x,file.path(old,"hox_library_shares.tsv"),
                c("assay","sample"),"%.6g",quantities=c("s_hox","e_hox"))
support <- x[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut")),by=.(assay,pair)]
h <- read_table(file.path(out,"excess/hox_pair_effects.tsv"))
h <- h[support[n_ctrl==1L & n_mut==1L],on=.(assay,pair),nomatch=NULL][,!c("n_ctrl","n_mut")]
compare_printed("25v4_hox_pairs",h,file.path(old,"hox_pair_effects.tsv"),c("assay","pair"),"%.5g")
files[group=="early_pairs" & table=="hox_library_shares",comparison:="25v4_hox_libraries"]
files[group=="early_pairs" & table=="hox_pair_effects",comparison:="25v4_hox_pairs"]

# 3. All 18 and 30 pair rows, including the absent diagnostics ----
for (edition in c("early_pairs","all_pairs")) {
  prefix <- if (edition=="early_pairs") "early" else "all"
  old <- file.path(history,edition)
  label <- paste0("25v5_",prefix,"_pairs")
  compare_printed(label,read_table(file.path(earlier,paste0(prefix,"_pairs.tsv"))),
       file.path(old,"pair_table.tsv"),c("assay","route","unit"),"%.5g")
  files[group==edition & table=="pair_table",comparison:=label]
  label <- paste0("25v5_",prefix,"_means")
  compare_printed(label,read_table(file.path(earlier,paste0(prefix,"_key_numbers.tsv"))),
       file.path(old,"key_numbers.tsv"),c("assay","route","quantity"),"%.4g",exact=c("n_units","n_negative"))
  files[group==edition & table=="key_numbers",comparison:=label]
}
# The added seven P12 summaries can be checked against the subsequent
# ungated table. Compare the same columns on all overlapping keys.
completed <- read_table(file.path(earlier,"early_completed.tsv"))
source <- read_table(file.path(history,"all_pairs/pair_table.tsv"))
source <- source[assay!="H3K27me3_adult" & route=="pairs",names(completed),with=FALSE]
compare_printed("25v5_completed",completed,source,c("assay","route","unit"),"%.5g")
added <- read_table(file.path(earlier,"completion_changes.tsv"))[status=="added"]
stopifnot(nrow(added)==28L,all(added$assay=="H2AK119ub_P12"),uniqueN(added$unit)==4L)
gate <- read_table(file.path(earlier,"threshold_changes.tsv"))
stopifnot(!any(gate$status=="changed"))
print(gate[,.N,by=status])

# 4. The old me3 table points at a removed copy. Check every other
# column and each exact original basename before using the retained file.
name <- "counts_H3K27me3_adult_pairs.tsv"
original <- read_table(file.path(history,"all_pairs",name))
now <- read_table(file.path(current,name))
stopifnot(all(original$path==file.path("/data2/codex/work/scratch/opus/other_assays/fragments",
                                       paste0(original$srr,".parquet"))),
          all(now$path==file.path("/data2/codex/work/retained/polycomb/fragments",
                                  paste0(now$srr,".parquet"))))
compare_tables("25v4_me3_paths",original[,!"path"],now[,!"path"],"sample")
files[group=="all_pairs" & table=="counts_H3K27me3_adult_pairs",comparison:="25v4_me3_paths"]
stopifnot(!anyNA(files$comparison))
fwrite(files,file.path(saved,"all_tables.tsv"),sep="\t")
print(files[,.(bytes_same=sum(same_as_current),compared_here=sum(!same_as_current)),by=group])
cat("Checked",nrow(files),"tables in three earlier snapshots. No raw data acquisition.\n")
