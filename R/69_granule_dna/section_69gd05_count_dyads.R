# 69_granule_dna/section_69gd05_count_dyads.R
# Do paired fragments cover both strands of CpGs selected in the lab?
# Unit    One mm10 forward C, strand and pair of inferred fragment ends.
# Inputs  69gd02 block and lane manifests, 56c targets, 62k Methbase counts,
#         155 retained blocks of binary events or a complete local remapping.
# Outputs 69_granule_dna/panels/{targets,first_three,first_six,all}/chr*.rds
#         and tables/{support,counts,choices}_*.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd05_count_dyads.R

source("shared/precision.R")
source("69_granule_dna/event_sources.R")
source("69_granule_dna/endpoint_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- Sys.getenv("BAP1_GRANULE_BLOCKS",file.path(work,"retained/granule_dna/blocks"))
tables <- "69_granule_dna/tables"
out <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
reports <- Sys.getenv("BAP1_GRANULE_REPORTS",tables)
selected <- "56_direction/selected"
mapped <- "62_mixture_critique/tables/mapped"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)
autosomes <- paste0("chr",1:19)
sizes <- read.delim("04_reference/tables/sequence.tsv")
chr_size <- setNames(sizes$length,sizes$chrom)
phases <- c(first_three=24000000L,first_six=48000000L,all=Inf)
chemistry <- data.frame(stage=rep(c("P7","P21"),each=2L),chem=rep(c("BS","OxBS"),2L))
assay_names <- with(chemistry,paste(stage,chem,sep="_"))
for (path in c(reports,file.path(out,c("targets",names(phases))))) {
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
}

# 1. Lane 1 precedes lane 2. No additional biological observation is
# created by splitting a library. Within a lane keep input spot order.
ranges <- read.delim(file.path(tables,"raw_inputs_all.tsv"))
lanes <- unique(ranges[c("run","sample","stage","chemical")])
lanes$lane <- ave(seq_len(nrow(lanes)),lanes$sample,FUN=seq_along)
stopifnot(identical(lanes$lane,rep(1:2,4)),identical(assay_names,
          unique(paste(lanes$stage,lanes$chemical,sep="_"))))
print(lanes)
if (!nzchar(Sys.getenv("BAP1_GRANULE_BLOCKS"))) {
  files <- read.delim(file.path(tables,"block_files.tsv.gz"))
} else {
  # 69gd04b emits one complete inventory per local archive.
  files <- do.call(rbind,lapply(lanes$run,function(run)
    read.delim(file.path(dirname(folder),paste0(run,"_files.tsv")))))
}
manifest <- merge(files,lanes,by="run",all=TRUE)
manifest <- manifest[order(manifest$run,manifest$first,manifest$file),]
expected <- unique(manifest[c("run","first","last")])
stopifnot(!anyNA(manifest),!anyDuplicated(manifest[c("run","first","file")]),
          nrow(expected)==nrow(ranges),all(expected==ranges[c("run","first","last")]),
          all(table(manifest$file)==nrow(ranges)))
for (phase in names(phases)) {
  roster <- read.delim(file.path(tables,paste0("raw_inputs_",phase,".tsv")))
  chosen <- ranges[ranges$first<=phases[phase],]
  stopifnot(nrow(roster)==nrow(chosen),all(roster==chosen))
}

# 2. Trace a duplicated molecule. Position is the same forward C on
# both strands. The call bit does not take part in the duplicate key.
example <- laboratory_targets("chr19",selected,mapped)
first_file <- manifest[manifest$file=="chr19.ev",][1,]
first_calls <- granule_events(file.path(folder,first_file$run,"1",first_file$file),
                              example$pos,chr_size[["chr19"]],first_file$bytes,first_file$sha256)
key <- endpoint_id(first_calls)
copy <- which(duplicated(key))[1]
if (!is.na(copy)) {
  copies <- which(key==key[copy])
  print(first_calls[copies,])
  print(literal_endpoints(first_calls[copies,],chr_size[["chr19"]]))
}
kept <- choose_copy(key,rep(TRUE,nrow(first_calls)))
print(support_record(dyad_counts(first_calls,kept,length(example$pos))))

# 3. The laboratory population includes all targets in any screen.
# Count T and C separately. The first and last choices operate within
# a lane-pooled assay, after mate, block, length or quality restrictions.
count_chromosome <- function(chr) {
  panel <- laboratory_targets(chr,selected,mapped)
  n <- length(panel$pos)
  size <- chr_size[[chr]]
  name <- paste0(chr,".rds")
  saveRDS(panel,file.path(out,"targets",name))
  by_phase <- setNames(vector("list",length(phases)),names(phases))
  for (j in seq_len(nrow(chemistry))) {
    age <- chemistry$stage[j]
    assay <- chemistry$chem[j]
    source_files <- manifest[manifest$stage==age & manifest$chemical==assay,]
    events <- assay_events(chr,panel,size,source_files,folder)
    stopifnot(all(events$pos==panel$pos[events$site]),all(diff(events$lane)>=0L))
    for (phase in names(phases)) {
      selected_events <- events[events$first<=phases[phase],]
      by_phase[[phase]][[j]] <- count_preparation(chr,age,assay,selected_events,size,n)
    }
  }
  summaries <- list()
  for (phase in names(phases)) {
    parts <- by_phase[[phase]]
    rules <- dimnames(parts[[1]]$counts)[[1]]
    counts <- array(0L,c(length(rules),n,4L,2L,2L),
                    dimnames=list(rules,NULL,assay_names,c("plus","minus"),c("T","C")))
    for (j in seq_along(parts)) counts[,,j,,] <- parts[[j]]$counts
    file <- file.path(out,phase,name)
    saveRDS(counts,file)
    details <- do.call(rbind,lapply(parts,"[[","details"))
    choices <- do.call(rbind,lapply(parts,"[[","choices"))
    product <- data.frame(chrom=chr,sites=n,bytes=file.size(file),sha256=block_digest(file))
    summaries[[phase]] <- list(counts=product,support=details,choices=choices)
  }
  cat(chr,n,"dyads in",length(phases),"sets of",length(rules),"count definitions\n")
  summaries
}
results <- parallel::mclapply(autosomes,count_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",results[[bad[1]]])

# 4. Sites with only one observed strand can inform a merged comparison
# but cannot identify within-CpG strand preference. Show both totals.
for (phase in names(phases)) {
  collect <- function(field) do.call(rbind,lapply(results,function(x) x[[phase]][[field]]))
  support <- collect("support")
  cat(phase,"\n")
  print(aggregate(cbind(unique_calls,retained,measured,paired)~stage+chem+rule,support,sum))
  for (field in c("support","choices","counts")) {
    write_precise(collect(field),file.path(reports,paste0(field,"_",phase,".tsv")))
  }
}
cat("Saved complete site-level panels and counting summaries in",out,"and",reports,"\n")
