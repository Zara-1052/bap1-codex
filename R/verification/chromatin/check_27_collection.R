# verification/chromatin/check_27_collection.R
# Reconstruct processing metadata at the time the ESC runtime log was
# written. Values describe the original host. No remote job is launched.
# Working directory: research/R
# Rscript verification/chromatin/check_27_collection.R
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
ref <- "../investigations/polycomb"
logs <- file.path(ref,"logs")
out <- "verification/chromatin"
root <- "27_esc/tables"
runs <- fread(file.path(root,"sources/conway_libraries.tsv"))
panel <- fread(file.path(root,"sampling/conway_ev_integrity.tsv"))
threads <- fread(file.path(root,"probe/parallel_counts.tsv"))[reference=="full"]
for (species_id in c("mouse","fly")) {
  j <- threads[species==species_id]
  stopifnot(identical(sort(j$threads),2:8),uniqueN(j[,.(spots,reported,unique,suppressed,labels_sha,sam_sha)])==1L)
}
# Historical budget and collection tests are records of earlier operating
# choices. Do not reuse those approvals or schedules for the translation.
allocations <- CJ(ordinary=c(2L,4L,7L),stage=c("none","archive","trim"),ready=c(FALSE,TRUE))
allocations[,reserved:=c(6L,4L,1L)[match(ordinary,c(2L,4L,7L))]]
allocations[,mapper:=ordinary+as.integer(ready & stage=="none")]
allocations[,total:=mapper+reserved+as.integer(stage!="none")]
stopifnot(all(allocations$total<=9L),all(allocations$mapper %in% threads$threads))
fwrite(allocations,file.path(out,"27_worker_choices.tsv"),sep="\t")
limits <- fread(file.path(logs,"conway_collection_limits.tsv"))
closeout <- fread(file.path(logs,"closeout_limits.tsv"))
stopifnot(all(diff(as.numeric(closeout$recorded_utc))>0),all(closeout$mask_terminal=="SRR37101506"))
plan <- rbindlist(lapply(c(12L,13L,14L,29L,43L,49L,61L),function(n) {
  x <- runs[,.(step,gsm,run_accession,cell,input_gsm)]
  x[,limit:=n]
  x[,operation:=fcase(step>=n,"deferred",step==n-1L,"current_only",default="eligible")]
  stopifnot(x[operation!="deferred",all(input_gsm %in% gsm)])
  x
}))
fwrite(plan,file.path(out,"27_collection_limits.tsv"),sep="\t")
stopifnot(min(tail(limits$maximum_profiles,1L),tail(closeout$esc_maximum,1L))==nrow(panel))
# Use integer whole seconds and separate microseconds to match Python's
# timestamp subtraction before converting to decimal seconds.
clock_part <- function(stamp) {
  x <- as.numeric(as.POSIXct(substr(stamp,1L,19L),format="%Y-%m-%dT%H:%M:%S",tz="UTC"))
  fraction <- ifelse(substr(stamp,20L,20L)==".",as.numeric(substr(stamp,21L,26L))/1e6,0)
  c(whole=x,fraction=fraction)
}
elapsed <- function(begin,end) sum(clock_part(end)-clock_part(begin))
at <- readLines(file.path(logs,"esc_runtime_current.log"),n=1L)
input <- list.files(logs,pattern="^esc_full_step_[0-9]+[.]log$",full.names=TRUE)
steps <- list()
for (path in input) {
  lines <- readLines(path,warn=FALSE)
  if (!length(lines) || !startsWith(tail(lines,1L),"exit 0 at ")) next
  end <- sub("^exit 0 at ","",tail(lines,1L))
  segment <- grep("/compact (mouse|fly) - .*/SRR[0-9]+/(mouse|fly)_[0-9]+[.]bin",lines,value=TRUE)
  if (!length(segment)) next
  status <- grep("mapper status 0 reader status 0",lines,value=TRUE)[1L]
  proof <- grep("'number': [0-9]+, 'threads': [0-9]+, 'mapped':",lines,value=TRUE)[1L]
  command <- segment[1L]
  name <- sub("^.*/(SRR[0-9]+)/(mouse|fly)_.*","\\1",command)
  organism <- sub("^.*/(mouse|fly)_[0-9]+[.]bin.*","\\1",command)
  number <- as.integer(sub("^.*'number': ([0-9]+), 'threads': .*","\\1",proof))
  workers <- as.integer(sub("^.*'threads': ([0-9]+), 'mapped':.*","\\1",proof))
  offset <- as.integer(sub("^.*_([0-9]+)[.]bin.*","\\1",command))
  seconds <- elapsed(command,status)
  duration <- elapsed(lines[1L],end)
  id <- as.integer(sub("^esc_full_step_([0-9]+)[.]log$","\\1",basename(path)))
  stopifnot(seconds>0,seconds<=duration+1)
  steps[[basename(path)]] <- data.table(step=id,run=name,number,offset,
           library=runs[run_accession==name,step]+1L,species=organism,threads=workers,
           seconds,total=duration,interleaved=any(grepl("conway_interleaved.py --threads",lines,fixed=TRUE)),
           log=basename(path),thread_minutes_per_million=seconds*workers/number*1e6/60,at_snapshot=elapsed(end,at)>=0)
}
all <- rbindlist(steps)[order(step)]
old <- all[at_snapshot==TRUE,!"at_snapshot"]
cost <- old[,.(pairs=sum(number),minutes=sum(total)/60,min_threads=min(threads),
               max_threads=max(threads)),by=.(library,run,species)]
cost[,complete:=as.integer(pairs==panel$post_trim[match(run,panel$run)])]
summary <- old[number>250000L,.(median=median(thread_minutes_per_million),min=min(thread_minutes_per_million),
        max=max(thread_minutes_per_million),count=.N),by=.(species,threads)]
write_precise(all,file.path(out,"27_mapper_segments.tsv"))
write_precise(cost,file.path(out,"27_snapshot_cost.tsv"))
write_precise(summary,file.path(out,"27_worker_minutes.tsv"))
compare_tables("27_snapshot_steps",old,file.path(ref,"results/conway_current_steps.tsv"),"step",
            c("seconds","total","thread_minutes_per_million"),atol=1e-9)
compare_tables("27_snapshot_cost",cost,file.path(ref,"results/conway_current_cost.tsv"),
            c("library","run","species"),"minutes",atol=1e-10)
cat(nrow(all),"logged mapper segments and",nrow(old),"at the saved intermediate snapshot\n")
