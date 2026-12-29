# 24_normalization/section_24nt_result_tables.R
# What uncertainty across collection dates accompanied each reported estimate?
# Unit is an offset for a mark on one collection date, or an ESC pair.
# Inputs are the 24nk class effects, 24nl calls, 24np comparisons and
# 24nv/w revised estimates. Outputs are date_intervals.tsv and report_tables.md
# in the main and exact-support table folders.
# Working directory is research/R
# Rscript 24_normalization/section_24nt_result_tables.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/method_labels.R")
source("shared/precision.R")
root <- peak_result_dir("24_normalization","tables")
assays <- c("H2AK119ub","H3K27ac","H3K27me3")

# Preserve numerical precision until the final printed cells.
markdown_rows <- function(df,counts=FALSE) {
  result <- lapply(df,function(column) {
    if (!is.numeric(column)) return(as.character(column))
    ifelse(is.na(column),"",sprintf(if (counts) "%.0f" else "%+.3f",column))
  })
  lines <- do.call(paste,c(result,sep=" | "))
  c(paste0("| ",paste(names(df),collapse=" | ")," |"),
    paste0("|---|",paste(rep("---:",ncol(df)-1L),collapse="|"),"|"),
    paste0("| ",lines," |"))
}
for (path in c(root,file.path(root,"exact"))) {
  adult <- fread(file.path(path,"adult_offsets_by_date.tsv"),colClasses=list(character="unit"))
  benchmark <- fread(file.path(path,"esc_benchmark.tsv"))
  null <- fread(file.path(path,"esc_null_control_k36.tsv"))
  units <- fread(file.path(path,"class_effects_summary.tsv"))
  fits <- rbindlist(lapply(file.path(path,paste0("peak_calls_",assays,".tsv")),fread))
  # The number of independent collection dates sets the
  # degrees of freedom. The depth row has no estimated variation.
  intervals <- adult[method %in% report_methods,{
    half <- if (.N>1L && sd(S)>0) qt(.975,.N-1L)*sd(S)/sqrt(.N) else NA_real_
    .(n=.N,mean=mean(S),lower=mean(S)-half,upper=mean(S)+half)
  },by=.(mark,method)]
  write_precise(intervals,file.path(path,"date_intervals.tsv"))
  lines <- character()
  for (assay in assays) {
    x <- intervals[mark==assay][order(match(method,report_methods))]
    d <- dcast(adult[mark==assay],method~unit,value.var="S")
    wide <- d[match(x$method,method)]
    description <- ifelse(is.na(x$lower),"",sprintf("%+.2f to %+.2f",x$lower,x$upper))
    printed <- cbind(data.table(method=x$method,`mean S`=x$mean,`95% t interval (dates)`=description),
                     wide[,!"method"])
    lines <- c(lines,paste("### Adult",assay,"offset by collection date"),"",markdown_rows(printed),"")
  }
  # Show pair 1 and pair 2 for all three ESC marks. Leave a blank cell
  # where a method was unavailable for the negative control.
  combined <- rbind(benchmark[,.(mark,method,unit,S)],null[,.(mark,method,unit,S)])
  esc <- dcast(combined[!is.na(S)],method~mark+unit,value.var="S",sep=" ")
  lines <- c(lines,"### ESC offset per submission pair compared to a_true from ChIP-Rx","",
            markdown_rows(esc),"")
  # The printed class comparison uses a subset of the full method list.
  selected <- c("method","readable_total","active","ov_up","ub_other","flank","quiet_inter",
                "quiet_genic","me3_only","ov_down","hox","far100")
  table <- units[system=="adult" & mark=="H2AK119ub" & method %in% report_methods,..selected]
  setorder(table,method)
  table <- table[order(match(method,report_methods))]
  lines <- c(lines,"### Adult H2AK119ub class effects in log2 units, mean across four dates","",
             markdown_rows(table),"")
  counts <- dcast(fits[design=="genotype"],method~mark+design,value.var=c("up","down"),sep=" ")
  setnames(counts,sub("^(up|down) (.*)$","\\2 \\1",names(counts)))
  setcolorder(counts,c("method",sort(setdiff(names(counts),"method"),method="radix")))
  lines <- c(lines,"### Fixed consensus peaks with BH FDR below 0.05, genotype model","",
             markdown_rows(counts,counts=TRUE))
  writeLines(lines,file.path(path,"report_tables.md"))
  print(intervals[mark=="H2AK119ub" & method %in% names(points_shown)])
}
cat("Saved the historical and exact-support tables in",root,"\n")

