source("verification/chromatin/compare_tables.R")
out <- "28_redteam/tables"
source_dir <- "../reviews/opus_redteam"
reference <- file.path(source_dir,"results")
read_result <- function(folder,name) fread(file.path(folder,name),sep="\t",na.strings=c("NA",""),integer64="double")
fresh <- function(name) read_result(out,name)
archived <- function(name) read_result(reference,name)
# R and the adapted original source read the complete 12-track release.
# Histograms retain rank multiplicity, so binary32 heights must match.
# Allow 1e-13 for log2 offsets, including all signs on every date.
target <- "verification/chromatin/fields/28r03b"
track <- read_result(target,"claim1_track_quantiles.tsv")
gate <- read_result(target,"claim1_gate_quantiles.tsv")
ready <- fresh("quiet_p99.tsv")
replay <- rbind(track[,.(lib,set="quiet",p99=quiet_q0.99)],
                track[,.(lib,set="quiet_outside_up",p99=quiet_outside_up_q0.99)],
                gate[,.(lib,set="lab_without_X",p99=lab_without_X)])
compare_tables("28r03b_heights",ready[,.(lib,set,p99)],replay,c("lib","set"))
offset <- read_result(target,"claim1_implied_offsets.tsv")
lab <- read_result(target,"claim1_gate_offsets.tsv")
dates <- sort(unique(as.character(ready$date)))
rows <- offset[statistic %in% c("quiet_q0.99","quiet_outside_up_q0.99")]
setnames(rows,paste0("d",0:3),dates)
rows[,statistic:=sub("_q0.99$","",statistic)]
rows <- rbind(rows,lab[statistic=="lab_without_X"])
long <- melt(rows,id.vars=c("statistic","offset_mean"),variable.name="date",
             value.name="offset",variable.factor=FALSE)
setnames(long,"statistic","set")
compare_tables("28r03b_offsets",fresh("quiet_offsets.tsv")[,date:=as.character(date)],long[,.(set,date,offset)],
               c("set","date"),"offset",atol=1e-13,thresholds=list(offset=0))
print(rows)
stopifnot(round(fresh("background_fraction.tsv")$mutant_background,2)==.15)
cat("The quiet-only exclusion is additional. The source program did not test it.\n")
