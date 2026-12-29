# 29_raw/section_29r20_p12_peak_history.R
# Which adult acquisitions already lie in a P12 consensus peak?
# Unit    an active adult H2AK119ub gain tested against three P12 marks and both genotypes
# Inputs  29j01 site roster, P12 DiffBind sheets and BEDs, and the 29a7 consensus rule
# Outputs 29_raw/tables/history/ source identities, individual and consensus overlaps and the earlier failed roster
# From research/R in mariner_env run
# Rscript 29_raw/section_29r20_p12_peak_history.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
source("29_polycomb/consensus_intervals.R")
out <- file.path(raw_root,"history")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
lab <- Sys.getenv("LAB_2","/data2/rs_256")
sheets <- file.path(lab,"workdir/DPA/samplesheets")
folder <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles")
marks <- c(ub="K119ub",ac="K27ac",me3="K27me3")
d <- joint_sites()
points <- centered_region(d,0L)
windows <- centered_region(d,2000L)
expected <- rep(1:4,each=2L)
files <- character()

# 29r20.1  Recover the failed four-pair assumption ----
# The current acetylation sheet has six rows and omits ctrl3 and
# mut2. The old sheet has four pairs but points to a former folder.
# Resolve its eight filenames in the present P12 BED collection.
current <- fread(file.path(sheets,"P12_K27acsamples_instance.csv"))
initial_error <- tryCatch({
  stopifnot(nrow(current)==8L,identical(current$Replicate,expected))
  "No error"
},error=function(e) conditionMessage(e))
print(current[,.(SampleID,Replicate,Condition)])
print(initial_error)
stopifnot(identical(current$SampleID,c("ctrl1","mut1","ctrl2","mut3","ctrl4","mut4")),
          initial_error!="No error")
older_path <- file.path(sheets,"K27acsamples_P12_08052025.csv")
older <- fread(older_path)
older[,resolved:=file.path(folder,"P12",basename(Peaks))]
stopifnot(!anyDuplicated(older$resolved),all(file.exists(older$resolved)),all(current$Peaks %in% older$resolved))
older[,present_in_short_sheet:=resolved %in% current$Peaks]
older[,first_error:=initial_error]
write_precise(older,file.path(out,"history_ac_sheet.tsv"))

# 29r20.2  Rebuild the released sets before using the genome annotation ----
# At each base require at least two libraries. Merge adjacent
# qualifying runs and retain at least 150 contiguous bases.
# A four-kb-window hit and a summit-base hit are separate outcomes.
reconstruct <- function(paths,reference,label,gt,base_key) {
  beds <- lapply(paths,read_intervals)
  rebuilt <- shared_bases(beds,required=2L)
  released <- touching(points,reference)>0L
  support <- vapply(beds,function(b)touching(points,b)>0L,logical(nrow(d)))
  hits <- touching(points,rebuilt)>0L
  present <- reference[rebuilt,on=coordinates,which=TRUE]
  stopifnot(!anyDuplicated(reference,by=coordinates),!anyDuplicated(rebuilt,by=coordinates))
  rebuilt[,in_release:=!is.na(present)]
  summary <- data.table(mark=label,condition=gt,all_original=nrow(reference),all_rebuilt=nrow(rebuilt),
      exact=sum(rebuilt$in_release),n=nrow(d),n_covered=sum(released),
      insufficient=sum(released & rowSums(support)<2L),disagree=sum(released!=hits))
  colnames(support) <- basename(paths)
  if (length(beds)==4L) {
    signal <- data.table(peak=released,window=touching(windows,reference)>0L,rebuild=hits,
       n=rowSums(support),n1=rowSums(support[,1:2]),n2=rowSums(support[,3:4]))
    setnames(signal,paste0(base_key,c("","_4kb","_rebuild","_n","_n1","_n2")))
  } else {
    signal <- data.table(rebuild=hits)
    setnames(signal,paste0(base_key,"_three"))
  }
  list(summary=summary,signal=signal,individual=support,intervals=rebuilt)
}

# 29r20.3  Preserve each source file and both acetylation versions ----
# A control peak and a mutant-only peak imply different histories.
# Do not borrow the adult mark label to define either event.
records <- list()
for (mark in names(marks)) {
  tag <- marks[[mark]]
  sheet_path <- file.path(sheets,paste0("P12_",tag,"samples_instance.csv"))
  sheet <- fread(sheet_path)
  files <- c(files,sheet_path)
  if (mark=="ac") {
    files <- c(files,older_path)
    sheet <- copy(older)
    sheet[,Peaks:=resolved]
  }
  stopifnot(nrow(sheet)==8L,identical(sheet$Replicate,expected))
  for (gt in c("ctrl","mut")) {
    paths <- sheet[Condition==gt][order(Replicate),Peaks]
    consensus <- file.path(folder,"consensus/P12",paste0("P12_",tag,"_",gt,".bed"))
    files <- c(files,consensus,paths)
    stopifnot(length(paths)==4L,all(file.exists(paths)))
    reference <- read_intervals(consensus)
    name <- paste("P12",mark,gt,sep="_")
    panel <- reconstruct(paths,reference,mark,gt,name)
    records[[name]] <- panel
    d <- cbind(d,panel$signal)
    if (gt=="ctrl" && mark %in% c("ac","me3"))
      stopifnot(identical(d[[name]],d[[paste0("P12_",mark)]]))
    if (mark=="ac") {
      trio <- current[Condition==gt,Peaks]
      small <- reconstruct(trio,reference,"ac_three",gt,name)
      records[[paste0(name,"_three")]] <- small
      d <- cbind(d,small$signal)
    }
  }
  for (suffix in c("","_4kb","_rebuild")) {
    baseline <- d[[paste0("P12_",mark,"_ctrl",suffix)]]
    mutant <- d[[paste0("P12_",mark,"_mut",suffix)]]
    d[,(paste0("P12_",mark,"_new",suffix)):=mutant & !baseline]
    d[,(paste0("P12_",mark,"_lost",suffix)):=baseline & !mutant]
  }
}
support <- rbindlist(lapply(records,"[[","summary"))
paths <- data.table(file=files,bytes=file.size(files),sha256=fingerprint(files))
print(support)
print(d[relative_new==TRUE,.N,by=.(P12_me3_ctrl,P12_me3_mut)])
history <- d[,c("landmark",grep("^P12_",names(d),value=TRUE)),with=FALSE]
write_precise(paths,file.path(out,"history_sources.tsv"))
write_precise(support,file.path(out,"history_support.tsv"))
saveRDS(history,file.path(out,"p12_memberships.rds"))
saveRDS(lapply(records,"[[","individual"),file.path(out,"p12_library_support.rds"))
saveRDS(lapply(records,"[[","intervals"),file.path(out,"p12_intervals.rds"))
cat("Saved all P12 classifications and support under",out,"\n")
