# verification/chromatin/check_28p2.R
# Confirm names and exact stride on every available candidate, then
# compare margins, marked counts, vector hits and junction coordinates
# under positive-only re-alignment. This does not recreate the missing
# 96M-pair inputs. Exact counts and record order are required here.
# Working directory: research/R
# Rscript verification/chromatin/check_28p2.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_spike/trimmed_pairs.R")
base <- "28_spike/tables"
out <- "verification/chromatin"
replay <- Sys.getenv("BAP1_SPIKE_REBUILD",file.path(Sys.getenv("TMPDIR",tempdir()),"spike_rebuilt"))
records <- fread(file.path(base,"input/prefix_receipts.tsv"))
checks <- list()
for (i in seq_len(nrow(records))) {
  lib <- records$library[i]
  files <- file.path(replay,"reads",paste0(lib,"_",1:2,".fq"))
  names <- file.path(tempdir(),paste0(lib,"_",1:2,".sub"))
  # Use a batch size that does not divide evenly by four so switching
  # buffers tests the phase of the sampled records.
  observed <- read_prefix(files,names,limit=records$candidate_pairs[i],stride=4L,batch=10007L)
  for (j in 1:2) {
    all <- readLines(files[j])
    keep <- (seq_along(all)-1L)%/%4L%%4L==0L
    stopifnot(identical(all[keep],readLines(names[j])))
  }
  checks[[lib]] <- cbind(library=lib,observed)
}
passed <- rbindlist(checks)
print(passed[,.(libraries=.N,pairs=sum(pairs),selected=sum(selected),mismatches=sum(name_mismatches))])
write_precise(passed,file.path(out,"28_order_checks.tsv"))
old <- file.path(base,"competitive/connected")
new <- file.path(base,"competitive/positive_check")
changes <- list()
for (type in c("pilot","expansion")) {
  get <- function(dir,name) fread(file.path(dir,type,paste0(name,".tsv")))
  for (sheet in c("species_counts_primary","vector_local_mates","puc19_junction_reads","library_summary")) {
    prepare <- function(dir) {
      data <- get(dir,sheet)
      if(sheet=="species_counts_primary") return(data[,.(library,field=species,value=pairs)])
      if(sheet=="vector_local_mates") return(melt(data[,field:=paste(element,filter)][,!c("element","filter")],
        id.vars="field",variable.name="library",variable.factor=FALSE))
      columns <- if (sheet=="library_summary") c("ecoli_pairs","ecoli_unique","ecoli_pairs_masked","ecoli_unique_masked") else names(data)[-1L]
      melt(data,id.vars="library",measure.vars=columns,variable.name="field",variable.factor=FALSE)
    }
    both <- merge(prepare(old),prepare(new),by=c("library","field"),all=TRUE,suffixes=c("_original","_positive"))
    both[,difference:=fcoalesce(value_positive,0L)-fcoalesce(value_original,0L)]
    changes[[paste(type,sheet)]] <- cbind(type,sheet,both)
  }
}
difference <- rbindlist(changes)
report <- difference[,.(comparisons=.N,changed=sum(difference!=0),max_abs=max(abs(difference))),by=.(type,sheet)]
print(report)
write_precise(difference,file.path(out,"28_positive_remap.tsv"))
write_precise(report,file.path(out,"28_positive_summary.tsv"))
stopifnot(difference[field %in% c("ecoli_pairs_masked","ecoli_unique_masked"),all(difference==0)])
cat("Raw and distinct calibration counts unchanged for every sample.\n")
