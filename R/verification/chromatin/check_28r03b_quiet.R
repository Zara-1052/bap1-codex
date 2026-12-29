source("verification/chromatin/compare_tables.R")
out <- "28_redteam/tables"
source_dir <- "../reviews/opus_redteam"
reference <- file.path(source_dir,"results")
read_result <- function(folder,name) fread(file.path(folder,name),sep="\t",na.strings=c("NA",""),integer64="double")
fresh <- function(name) read_result(out,name)
archived <- function(name) read_result(reference,name)
# The isolated BigWig source replay writes two distinct quiet populations.
# Test them immediately and separately from the change in chromosome set.
target <- "verification/chromatin/fields/28r03b"
track <- read_result(target,"claim1_track_quantiles.tsv")
expected <- rbind(track[,.(lib,set="quiet",p99=quiet_q0.99)],
                track[,.(lib,set="quiet_outside_up",p99=quiet_outside_up_q0.99)])
heights <- fresh("quiet_p99.tsv")[set!="lab_without_X",.(lib,set,p99)]
compare_tables("28r03b_quiet_p99",heights,expected,c("lib","set"))
offset <- read_result(target,"claim1_implied_offsets.tsv")
rows <- offset[statistic %in% c("quiet_q0.99","quiet_outside_up_q0.99")]
observed <- fresh("quiet_offsets.tsv")[set!="lab_without_X"]
observed[,date:=as.character(date)]
setnames(rows,paste0("d",0:3),sort(unique(observed$date)))
rows[,statistic:=sub("_q0.99$","",statistic)]
long <- melt(rows,id.vars=c("statistic","offset_mean"),variable.name="date",value.name="offset",variable.factor=FALSE)
setnames(long,"statistic","set")
compare_tables("28r03b_quiet_offsets",observed,long[,.(set,date,offset)],c("set","date"),
               "offset",atol=1e-13,thresholds=list(offset=0))
print(rows)
sets <- fresh("reference_sets.tsv")
print(sets[population %in% c("readable autosomes","quiet")])
print(read_result("verification/chromatin/fields","28r01b_support.tsv")[,lapply(.SD,sum),.SDcols=-"chrom"])
