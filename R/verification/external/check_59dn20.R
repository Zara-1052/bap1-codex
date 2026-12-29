# Rscript verification/external/check_59dn20.R
# Read the two historical reports in their original order.
# Counts must be exact. Display precision permits 0.005 absolute
# on two-decimal estimates, as in the historical table audit.
source("59_cerebellar_dnmt/filter_effects.R")
source("verification/external/cerebellar_checks.R")
report <- "59_cerebellar_dnmt/report"
read_table <- function(name) read_tsv(file.path(report,paste0(name,".tsv")))
cells <- function(path) {
  text <- readLines(file.path(study_archive,path))
  lapply(text[startsWith(text,"| ")],function(line) {
    values <- strsplit(line,"|",fixed=TRUE)[[1]]
    trimws(values[-(1:2)])
  })
}
parse_numbers <- function(text) {
  line <- paste(text,collapse=" ")
  line <- gsub(",(?=[0-9]{3})","",line,perl=TRUE)
  line <- gsub("−","-",line,fixed=TRUE)
  as.numeric(regmatches(line,gregexpr("-?[0-9]+(?:\\.[0-9]+)?",line,perl=TRUE))[[1]])
}
compare_cells <- function(table,row,displayed,computed,exact=FALSE) {
  seen <- parse_numbers(displayed)
  actual <- as.numeric(computed)
  if (length(seen)!=length(actual)) {print(displayed);print(actual);stop(table," row ",row)}
  result <- data.frame(table,row,item=seq_along(seen),seen,actual,error=abs(seen-actual),limit=if (exact) 0 else .005)
  if (any(result$error>result$limit)) {print(result);stop("Reported precision exceeded")}
  result
}
direct <- cells("README.md")
filter_text <- cells("filter.md")
stopifnot(length(direct)==25L)
levels <- read_table("total_by_group")
support <- read_table("screen11_support")
sparse <- read_table("direction")
raw <- read_table("read_filter")
qc <- read_table("read_overlap")
rows <- list()
for (i in 1:8) {
  rows[[length(rows)+1L]] <- compare_cells("level",i,direct[[i+1]],unlist(levels[i,-1]))
  rows[[length(rows)+1L]] <- compare_cells("support",i,direct[[i+10]],unlist(support[i,-1]),TRUE)
}
for (i in 1:6) {
  r <- direct[[i+19L]]
  sample <- sparse$sample[i]
  if (sample!="difference")
    rows[[length(rows)+1L]] <- compare_cells("paired sites",i,r[1],unlist(sparse[i,c("minimum","maximum")]),TRUE)
  entries <- if (sample=="difference") c("centered","centered_lo","centered_hi") else
             if (sample=="WT_cerebellum") character() else "centered"
  rows[[length(rows)+1L]] <- compare_cells("slopes",i,r[2:3],unlist(sparse[i,c("paired","lo","hi",entries)]))
}
for (i in 1:4) {
  rows[[length(rows)+1L]] <- compare_cells("filter summary",i,filter_text[[i+1]],unlist(raw[i,2:11]))
  rows[[length(rows)+1L]] <- compare_cells("raw counts",i,filter_text[[i+6]],unlist(qc[i,-1]),TRUE)
}
tests <- do.call(rbind,rows)
write_precise(tests,"verification/external/59dn20_report.tsv")
print(aggregate(error~table,tests,max))
fix <- read_table("rounding")
stopifnot(fix$direct==.84,fix$via_decimal_half_up==.85,fix$via_R==.84,
          abs(fix$value-.85)>.005,abs(fix$value-.84)<.005)
# These are verification of the old files and logs. A successful
# source command is not evidence that it ran in the translation.
markdown <- list.files(study_archive,pattern="[.]md$",full.names=TRUE)
for (file in markdown) {
  text <- paste(readLines(file),collapse="\n")
  links <- regmatches(text,gregexpr("\\]\\([^)]+\\)",text,perl=TRUE))[[1]]
  targets <- sub("#.*$","",substr(links,3,nchar(links)-1))
  local <- targets[!grepl("^https?://",targets)]
  gone <- local[!file.exists(file.path(dirname(file),local))]
  if (length(gone)) {print(gone);stop(file)}
  cat(basename(file),length(local),"archived local links resolved\n")
}
for (stage in c("check","extract","measure","balance","figure","conditional","raw_sources","raw_map","raw_summary")) {
  lines <- readLines(file.path(study_archive,"logs",paste0(stage,".log")))
  stopifnot("exit 0" %in% lines)
}
cat(nrow(tests),"values and counts audited across all five tables\n")
