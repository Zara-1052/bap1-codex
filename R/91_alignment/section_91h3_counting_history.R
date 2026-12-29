# 91_alignment/section_91h3_counting_history.R
# Why can a run look pair-counted by parity yet reproduce with read counts?
# Unit  laboratory script line, installed function or normalized count file
# Inputs  91h parity tables, 91h2 probes, installed DiffBind source and DPA scripts
# Outputs  91_alignment/tables/{counting_mode,lab_counting,package_counting}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91h3_counting_history.R
# Use R from the laboratory diffbind environment.

suppressPackageStartupMessages({library(data.table);library(DiffBind)})
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables"
dpa <- "/data2/rs_256/workdir/DPA"
files <- list.files(dpa,"[.]R$",full.names=TRUE)
terms <- "dba[.]count|mapQCth|bRemoveDuplicates|bUseSummarizeOverlaps|[$]config"

# 91h3.1  Inspect the option at the call, then find the package default -----
lab <- rbindlist(lapply(files,function(f) {
    lines <- readLines(f,warn=FALSE)
    idx <- grep(terms,lines)
    if (!length(idx)) return(NULL)
    data.table(script=basename(f),line=idx,code=lines[idx])
}))
print(lab)
pkg <- asNamespace("DiffBind")
functions <- c("dba.count","pv.check","pv.counts","pv.DEinitDESeq2","pv.DESeq2")
body <- rbindlist(lapply(functions,function(f) {
    lines <- capture.output(print(get(f,envir=pkg)))
    data.table(routine=f,line=seq_along(lines),code=lines)
}))
print(body[grepl("mapQCth|bLowMem <- bRecentered",code)])
write_precise(lab,file.path(out,"lab_counting.tsv"))
write_precise(body,file.path(out,"package_counting.tsv"))

# 91h3.2  The verifier inferred two bands and directly tested five files ----
# The separation below describes these measured files. This is not a
# universal threshold for other experiments. Two actual full-sheet tests
# follow in 91k, three other runs have two directly probed columns each.
first <- fread(file.path(out,"parity_first.tsv"))
second <- fread(file.path(out,"parity_second.tsv"))
comparison <- merge(first,second,by.x="run",by.y="table",all=TRUE)
comparison[,evidence:=fcase(
   grepl("250823_Bap1_early_K119ub|260929_adult_Ring1B_3rep",run),"full sheet",
   grepl("261012_Milo_K119ub_ctrl_dev|261011_Milo_H2AK119ub_ctrl_dev|260401_Milo_H2AzUb_mut_developmental",run),
        "two columns",default="parity only")]
probes <- rbindlist(lapply(list.files(file.path(out,"summits"),"_summary.tsv$",full.names=TRUE),fread))
stopifnot(nrow(probes)==10L,all(probes[summits==TRUE,constant]==1))
comparison[,revised:=fcase(evidence!="parity only","reads",even_mean<=.526,"pairs",
                  even_mean>=.597,"reads",default="unclear")]
comparison[,changed:=sub(" .*","",predicted_mode)!=revised]
print(comparison[,.(runs=.N,range_low=min(even_mean),range_high=max(even_mean)),by=.(evidence,revised)])
print(comparison[changed==TRUE,.(run,mean_even,predicted_mode,revised,evidence)])
write_precise(comparison,file.path(out,"counting_mode.tsv"))
cat("Saved sources and counting-mode inferences for",nrow(comparison),"tables in",out,"\n")
