# Rscript verification/chromatin/check_25v8_console.R from research/R
# The early and partial logs changed at different times. Compare the
# complete printed tables at their actual precision, including all blanks.
# NumPy rounds scaled values to nearest-even before printing.
source("verification/chromatin/compare_tables.R")
dir <- "../investigations/ub_composition/other_assays/logs"
root <- "25_assays/tables"
saved <- "verification/chromatin/history/check_means"
read <- function(name) fread(file.path(root,paste0(name,".tsv")),na.strings=c("","NA"))
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
git_text <- function(id) system2("git",c("--no-pager","--no-optional-locks","-C","..","cat-file","blob",id),
                                     stdout=TRUE)
parse_rows <- function(lines,ids) {
  fields <- strsplit(trimws(lines)," +")
  stopifnot(length(unique(lengths(fields)))==1L)
  tab <- as.data.table(do.call(rbind,fields[-1L]))
  setnames(tab,fields[[1L]])
  numeric <- setdiff(names(tab),ids)
  tab[,(numeric):=lapply(.SD,as.numeric),.SDcols=numeric]
  tab
}
as_printed <- function(x,places=3L) round(x*10^places)/10^places
compare <- function(label,fresh,observed,ids,places=3L) {
  a <- fresh[,names(observed),with=FALSE]
  numeric <- setdiff(names(a)[vapply(a,is.numeric,logical(1))],ids)
  a[,(numeric):=lapply(.SD,as_printed,places=places),.SDcols=numeric]
  compare_tables(label,a,observed,ids,directory=saved)
}

# 1. Membership expanded from three assays to five assay/route
# combinations and then six. Grouped summaries use the same pairs.
studies <- list(early=git_text("fe7c321cdd2e2631b7193b80ab3c7550bf635125"),
                interim=readLines(file.path(dir,"summary_partial.log")),
                final=readLines(file.path(dir,"summary.log")))
effect <- read("share/unit_effects")[definition=="historical" & assay!="H2AK119ub_adult_reference"]
summary <- read("share/mean_effects")[definition=="historical" & assay!="H2AK119ub_adult_reference" & cohort=="all"]
for (phase in names(studies)) {
  log <- studies[[phase]]
  blocks <- grep("^=== ",log)
  units <- means <- list()
  for (j in seq_along(blocks)) {
    start <- blocks[j]
    header <- strsplit(log[start]," +")[[1L]]
    info <- data.table(assay=header[2L],route=sub("route=","",header[4L]),dedup=header[6L])
    cutoff <- min(which(seq_along(log)>start & grepl("^unit_type +n_units",log)))
    units[[j]] <- cbind(info,parse_rows(log[(start+1L):(cutoff-1L)],c("unit_type","unit")))
    means[[j]] <- cbind(info,parse_rows(log[cutoff:(cutoff+2L)],"unit_type"))
  }
  ages <- function(x) switch(phase,early=x[route=="pairs" & assay!="H3K27me3_adult"],
                            interim=x[assay!="H3K27me3_adult"],final=x)
  keys <- c("assay","route","dedup","unit_type")
  compare(paste0(phase,"_unit_log"),ages(effect),rbindlist(units),c(keys,"unit"))
  compare(paste0(phase,"_average_log"),ages(summary),rbindlist(means),keys)
}

# 2. The interim printed excess diagnostics already contain the P12
# H2AK119ub ratios missing from the older 5794ed59 snapshot.
conditions <- read("excess/snr_diagnostic")[release=="reported"]
averages <- read("revisions/class_means/date_and_pair_means")
for (phase in c("snr_partial","snr_diagnostic")) {
  log <- readLines(file.path(dir,paste0(phase,".log")))
  blocks <- grep("^===",log)
  units <- means <- list()
  for (j in seq_along(blocks)) {
    start <- blocks[j]
    header <- strsplit(log[start]," +")[[1L]]
    info <- data.table(assay=header[2L],unit_type=header[4L])
    stop <- min(which(seq_along(log)>start & startsWith(log,"mean:")))
    units[[j]] <- cbind(info,parse_rows(log[(start+1L):(stop-1L)],"unit"))
    values <- jsonlite::fromJSON(gsub("'",'"',sub("^mean: ","",log[stop]),fixed=TRUE))
    means[[j]] <- cbind(info,as.data.table(values))
  }
  eligible <- function(x) if (phase=="snr_partial") x[assay!="H3K27me3_adult|pairs"] else x
  compare(paste0(phase,"_values"),eligible(conditions),rbindlist(units),c("assay","unit_type","unit"))
  compare(paste0(phase,"_means"),eligible(averages),rbindlist(means),c("assay","unit_type"))
}

# 3. Compare every cell of the two headline matrices, including the NaNs
# that replaced the unmasked low-enrichment values.
initial <- git_text("04490e20fe7e15c6a1f08a8406dac1d1eb7f95cf")
revised <- readLines(file.path(dir,"key_numbers.log"))
end <- grep("class +lambda",revised)
reports <- list(initial=initial,updated=revised[seq_len(end-1L)])
for (phase in names(reports)) {
  lines <- reports[[phase]]
  lines[1L] <- sub("^assay","quantity",lines[1L])
  old <- parse_rows(lines[-2L],"quantity")
  means <- if (phase=="initial") read("revisions/first_reports/all_key_numbers") else
    read("pairs/key_numbers")[cohort=="all" & release=="reported"]
  data <- dcast(means[route=="pairs"],quantity~assay,value.var="mean")
  compare(paste0(phase,"_key_log"),data,old,"quantity")
}
dilution <- parse_rows(revised[end:length(revised)],"class")
compare("dilution_log",read("pairs/dilution_check")[release=="reported"],dilution,"class")
id <- c("public_name","srr","lab_library","closest_lab_library","assigned_is_closest")
adult <- parse_rows(readLines(file.path(dir,"me3_identity.log")),id)
adult[,assigned_is_closest:=as.logical(assigned_is_closest)]
compare("assignment_log",read("routes/me3_identity"),adult,c("public_name","srr"),4L)
cat("All successive assay summaries, earlier omissions, late P12 diagnostics and printed identity values matched\n")
