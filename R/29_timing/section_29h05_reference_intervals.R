# 29_timing/section_29h05_reference_intervals.R
# Which external positive and active intervals can set the scale independently of the selected sites?
# Unit    a 4,001 bp control interval free of any of the 5,037 target windows
# Inputs  29a2 reference and historical release, 29c04 masks, 29h01 target windows and 02b signal tracks
# Outputs 29_timing/tables/ all control eligibility flags, 16-library control signals and the published handoff
# From research/R in mariner_env run
# Rscript 29_timing/section_29h05_reference_intervals.R

library(data.table)
setDTthreads(1L)
source("29_timing/age_panels.R")
out <- timing_root
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
d <- timing_cohort()
core <- centered_region(d,2000L)
masks <- readRDS(file.path(study_tables,"masks.rds"))
files <- anchor_paths()
prior <- "29_polycomb/tables/legacy"
late <- fread(file.path(prior,"late_reference.tsv.gz"))
active <- fread(file.path(prior,"original_me3_ac.tsv.gz"))
columns <- c("landmark","chrom","start","end","center","persistent","group")

# 29h05.1  Select separate reference groups on the training chromosomes ----
# The positive population starts from H3K27me3 peaks. The second
# population starts from the historical acetylated intervals. Exclude
# any overlap with a target window from both populations.
late[,landmark:=paste0("reference_",.I-1L)]
high <- copy(late)
high[,c("start","end"):=list(center-2000L,center+2001L)]
high[,persistent:=also_P60 & !active_reference]
high[,group:="positive"]
high[,target:=touching(high,core)>0L]
high[,keep:=!held & !target]
active[,landmark:=paste0("legacy_",.I-1L)]
low <- copy(active)
low[,c("start","end"):=list(center-2000L,center+2001L)]
low[,group:="active"]
low[,held:=chrom %in% heldout]
low[,clear4:=clear_of_masks(low,masks)]
low[,target:=touching(low,core)>0L]
low[,late_coverage:=touching(low,read_intervals(files["P60_me3"]))>0L |
                     touching(low,read_intervals(files["normal_me3"]))>0L]
low[,persistent:=touching(centered_region(low,0L),read_intervals(files["P60_ac"]))>0L]
low[,keep:=clean & !held & clear4 & !target & !late_coverage]
control <- rbind(high[keep==TRUE,..columns],low[keep==TRUE,..columns])
stopifnot(!anyDuplicated(control$landmark),all(touching(control,core)==0L),all(control$end-control$start==4001L))
print(control[,.N,by=.(group,persistent)])
decisions <- rbind(high[,.(landmark,group,held,target,persistent,keep)],
           low[,.(landmark,group,held,target,persistent,keep,clean,clear4,late_coverage)],fill=TRUE)
write_precise(decisions,file.path(out,"reference_inclusion.tsv.gz"))

# 29h05.2  Measure both ages in each selected interval ----
# Integrate the 50 bp tracks over all 4,001 covered bases including
# partial edge bins. The adult positive measurements should also
# equal their independent values in the 29a2 late reference.
tracks <- unlist(lapply(age_labels,age_tracks),use.names=FALSE)
measured <- parallel::mclapply(tracks,function(track)signal_at(control,track,bins),mc.cores=workers)
bad <- which(!vapply(measured,is.numeric,TRUE))
if (length(bad)) stop("Problem with track ",tracks[bad[1L]]," ",measured[[bad[1L]]])
values <- as.data.table(setNames(measured,tracks))
stopifnot(all(is.finite(as.matrix(values))))
ids <- match(control[group=="positive",landmark],late$landmark)
for (track in age_tracks("adult"))
  stopifnot(max(abs(late[[track]][ids]-values[[track]][control$group=="positive"]))<1e-6)
panel <- cbind(control,values)
saveRDS(panel,file.path(out,"timing_reference_full.rds"))
write_precise(panel,file.path(out,"timing_reference_plot.tsv.gz"),digits=9L)
cat("Saved",nrow(panel),"reference intervals and",length(tracks),"signals each under",out,"\n")
