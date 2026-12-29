# 29_chromhmm/section_29ch10_model_comparison.R
# Could any of these intervals be a state in the Hi-C project models?
# Unit    one local model assignment on each exported state bin, then on every shared base
# Inputs  29ch01 segments, 29ch07 bins, three intersect or five-mark models and the union model
# Outputs model palettes, state-bin correspondence and independent segment overlap
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch10_model_comparison.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("29_chromhmm/covered_bins.R")
source("shared/intervals.R")
folder <- "/data2/rs_256/hic/cool/mariner_hi-c/cluster/outputs/bap1_late"
sizes <- fread(file.path(out,"chromosomes.tsv"))
states <- fread(file.path(out,"state_segments.tsv.gz"))
bins <- readRDS(file.path(out,"state_bins.rds"))
dest <- file.path(out,"models")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
models <- data.table(model=c("hic12_5mark","hic15_9mark_intersect","hic18_9mark_intersect","hic15_9mark_union"),
    size=c(12L,15L,18L,15L),run=c("chromHMM","chromHMM_9mark_intersect",
       "chromHMM_9mark_intersect","chromHMM_9mark_union"))
models[,path:=file.path(folder,run,fifelse(size==12L,"learned_model",paste0("learned_model_",size)))]
models[,dense:=file.path(path,paste0("cerebellum_late_",size,"_dense.bed"))]
models[,segments:=file.path(path,paste0("cerebellum_late_",size,"_segments.bed"))]
models[,rename:=file.path(folder,run,paste0(size,"state_rename_cerebellum.txt"))]
models[,c("md5","modified"):=list(unname(tools::md5sum(segments)),
        as.character(as.Date(file.mtime(segments),tz="UTC")))]
models[!file.exists(rename),rename:=NA_character_]
write_precise(models,file.path(dest,"model_sources.tsv"))

# 29ch10.1  Do the numbers and colors occur in a local model? ----
# Compare all four assignments simultaneously. A matching palette
# identifies a compatible state count but cannot establish the model.
colors <- unique(states[,.(number,color)])
palettes <- correspondence <- all_matches <- list()
for (i in 1:3) {
  model <- models[i]
  dense <- fread(model$dense,header=FALSE,skip=1L,select=c(1:4,9),
               col.names=c("chrom","start","end","number","color"))
  renaming <- fread(model$rename,header=FALSE,col.names=c("id","name"))
  renaming[,number:=as.integer(sub("^E","",id))]
  palette <- unique(dense[,.(number,color)])
  stopifnot(nrow(palette)==model$size,!anyDuplicated(palette$number))
  palette[,matching:=!is.na(colors[palette,on=c("number","color"),which=TRUE])]
  palettes[[model$model]] <- palette
  cat(model$model,"matching state labels and colors",sum(palette$matching),"of four\n")

  # 29ch10.2  Which model labels fall on the actual selected positions? ----
  # Dominant states with poor correspondence in other bins rule out
  # exact reuse. The denominator is the same set of bins in each model.
  main <- dense[chrom %in% sizes$chrom]
  bounds <- bin_bounds(main,sizes)
  width <- bounds$last-bounds$first+1L
  key <- rep(bounds$first-1L,width)+sequence(width)
  stopifnot(!anyDuplicated(key))
  assigned <- integer(sum(sizes$bins))
  assigned[key] <- rep(main$number,width)
  by_state <- rbindlist(lapply(names(bins),function(label) {
    index <- bins[[label]]
    records <- data.table(hic_state=assigned[index])
    counts <- records[,.(bins=.N),by=hic_state]
    counts[,share:=bins/length(index)]
    counts[,hic_name:=renaming$name[match(hic_state,renaming$number)]]
    counts[hic_state==0L,hic_name:="unassigned"]
    counts[,state_251230:=label]
    counts[order(-bins,hic_state)]
  }))
  correspondence[[model$model]] <- by_state
  all_matches[[model$model]] <- lapply(bins,function(index) assigned[index])
}
profiles <- rbindlist(correspondence,idcol="model")
print(profiles[,head(.SD,2L),by=.(model,state_251230)])
write_precise(rbindlist(palettes,idcol="model"),file.path(dest,"palettes.tsv"))
write_precise(profiles,file.path(dest,"hic_model_correspondence.tsv"))
saveRDS(all_matches,file.path(dest,"assigned_state.rds"))

# 29ch10.3  Compare the two 15-state alternatives at base resolution ----
# Use the same chromosomes as the state summaries in the reported
# comparison. Retain wider denominators including Y, then all
# exported segments, to show the effect of those exclusions.
pieces <- list()
for (i in c(2L,4L)) {
  model <- models[i]
  d <- fread(model$segments,header=FALSE,col.names=c("chrom","start","end","hic_state"))
  subset <- states[id %in% c("S3","S2","S14")]
  hit <- suppressWarnings(GenomicRanges::findOverlaps(as_bed_ranges(subset),as_bed_ranges(d)))
  a <- S4Vectors::queryHits(hit)
  b <- S4Vectors::subjectHits(hit)
  shared <- pmin(subset$end[a],d$end[b])-pmax(subset$start[a],d$start[b])
  details <- data.table(state=subset$id[a],row=subset$row[a],main=subset$main[a],hic_state=d$hic_state[b],bp=shared)
  totals <- subset[,.(all_bp=sum(end-start)),by=.(state=id)]
  pairs <- details[,.(bp=sum(bp),main_bp=sum(bp[main])),by=.(state,hic_state)]
  pairs[,shared_bp:=sum(bp),by=state]
  pairs[totals,on="state",all_bp:=i.all_bp]
  pairs[,share:=main_bp/sum(main_bp),by=state]
  pairs[,c("with_Y","share_all"):=list(bp/shared_bp,bp/all_bp)]
  pieces[[model$model]] <- pairs[order(state,-main_bp,hic_state)]
  write_precise(details,file.path(dest,paste0(model$model,"_pieces.tsv.gz")))
}
overlaps <- rbindlist(pieces,idcol="model")
print(overlaps[,head(.SD,4L),by=.(model,state)])
write_precise(overlaps,file.path(dest,"segment_correspondence.tsv"))
cat("Saved model identities and independent segment overlap in",dest,"\n")
