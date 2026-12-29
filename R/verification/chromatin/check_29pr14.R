# Rscript verification/chromatin/check_29pr14.R from research/R
# The non-CG comparison first ran under a revision recoverable only by
# its hash. Check all surviving printed measurements and unsupported
# cells separately from the later complete files. No missing source is run.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
earlier <- "../investigations/polycomb/logs"
registered <- fread("29_protocol/tables/entry_scripts.tsv")
inputs <- "29_sides/tables/noncg"
out <- "verification/chromatin/history/check_noncg"
dir.create(out,showWarnings=FALSE)
missing <- fread("29_protocol/tables/expanded/still_missing.tsv")
entry <- missing[program=="side_noncg_test.py" & state=="completed"]
stopifnot(nrow(entry)==1L,entry$invocations==2L)
receipts <- list()
for (group in c("combined","pilot")) {
  label_id <- paste0("side_nonCG_analyze_",group)
  log <- readLines(file.path(earlier,paste0(label_id,".log")))
  visit <- registered[label==label_id]
  stopifnot(nrow(visit)==1L,visit$exit==0L,visit$script_sha==entry$sha,
            !visit$agrees_with_current,any(startsWith(log,paste0(entry$sha,"  "))),
            startsWith(tail(log,1L),"exit 0 "))
  header <- grep("^ +source +context +scope +n ",log)
  stopifnot(length(header)==1L)
  rows <- strsplit(trimws(log[header:(length(log)-1L)])," +")
  ids <- c("source","context","scope")
  stopifnot(length(unique(lengths(rows)))==1L)
  expected <- as.data.table(do.call(rbind,rows[-1L]))
  setnames(expected,rows[[1L]])
  numeric <- setdiff(names(expected),ids)
  expected[,(numeric):=lapply(.SD,as.numeric),.SDcols=numeric]
  current <- fread(file.path(inputs,paste0("side_noncg_",group,"_effects.tsv")),
                   na.strings=c("","NA"))
  selected <- current[scope=="complete" & min_n==10L & region=="outer" & context %in% c("CA","CAC","CY")]
  precise <- selected[,names(expected),with=FALSE]
  data <- copy(precise)
  # The source console used three decimal places. Preserve the sign
  # of missingness, retain real zero counts and compare literal digits.
  data[,(numeric):=lapply(.SD,function(z)round(z*1000)/1000),.SDcols=numeric]
  compare_tables(group,data,expected,ids,directory=out)
  full <- merge(precise,expected,by=ids,suffixes=c("_R","_printed"))
  full[,source_log:=paste0(label_id,".log")]
  receipts[[group]] <- full
}
results <- rbindlist(receipts)
write_precise(results,file.path(out,"early_values.tsv"))
print(results[context=="CAC",.(source,n_R,estimate_R,estimate_printed,chr_low_printed,chr_high_printed)])
cat(nrow(results),"early comparisons matched at recorded precision. Earlier source unavailable.\n")
