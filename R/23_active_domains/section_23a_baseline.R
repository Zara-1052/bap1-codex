# 23_active_domains/section_23a_baseline.R
# Do active sites gaining H2AK119ub also gain H3K27me3, and what makes
# them different from the active sites used as comparators?
# Unit: a segment with fixed control class, H2AK119ub call and ac-peak bit.
# Inputs: 22a segments, 22d full-pair counts and earlier P12 records.
# Outputs: tables/reproduce_*.tsv, profiles/pair*.rds and class summaries.
# Working directory: research/R
# Rscript 23_active_domains/section_23a_baseline.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("23_active_domains/segment_profiles.R")
base <- overlay_root
out <- peak_result_dir("23_active_domains","tables")
for (where in c("profiles","historical")) dir.create(file.path(out,where),recursive=TRUE,showWarnings=FALSE)
meta <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[!mark %in% c("ring1b","me1")]
meta[,pair_id:=as.integer(sub(".*([0-9])$","\\1",library))]
setorder(meta,stage,assay,genotype,library)
segments <- readRDS(file.path(base,"segments.rds"))
setDT(segments)
stopifnot(all(segments$seg==seq_len(nrow(segments))-1L), !anyDuplicated(meta$library))
all_bins <- sum(segments$n_bins)
pairs <- sort(unique(meta[stage=="adult" & assay=="H3K27me3",pair_id]))

# 23a.1  Return to individual segment counts ----
# Preparation depth is the sum over all readable segments, not just active
# chromatin. Check the sum against the separate class counts in chapter 22.
count_one <- function(id) {
  z <- readRDS(file.path(base,"counts",paste0(id,".rds")))
  if (sum(z$segment_counts)!=z$counts$readable_total) stop("Missing segment counts for ",id)
  z$segment_counts
}
counts <- vapply(meta$library,count_one,integer(nrow(segments)))
depth <- colSums(counts)
registered <- fread("22_ubiquitin/tables/class_counts.tsv")
stopifnot(all(depth==registered$readable_total[match(names(depth),registered$library)]))
meta[,readable_total:=depth[library]]
fwrite(meta,file.path(out,"library_counts.tsv"),sep="\t")
cat(nrow(segments),"segments,",ncol(counts),"preparations,",all_bins,"readable bins\n")

# 23a.2  Compare adult H3K27me3 share within each numbered pair ----
# Only a control class of 4 is active. The four H3K27me3 comparisons use
# adult controls and mutants of the same number, in three collection dates.
adult <- meta[assay=="H3K27me3" & stage=="adult"]
class_cell <- class_names[segments$lab+1L]
overlay <- overlay_names[segments$ovl+1L]
cell <- paste(class_cell,overlay,sep="__")
rows <- lapply(seq_len(nrow(adult)),function(i) {
  id <- adult$library[i]
  n <- rowsum(matrix(counts[,id],ncol=1L),cell)
  location <- readRDS(file.path(base,"counts",paste0(id,".rds")))$cells
  names(location) <- paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__")
  data.table(library=id,genotype=adult$genotype[i],pair=paste0(adult$date[i],"_p",adult$pair_id[i]),
             cell=rownames(n),n=n[,1L],n_orig=location[rownames(n)],readable=depth[id])
})
by_cell <- rbindlist(rows)
stopifnot(all(by_cell$n==by_cell$n_orig))
fwrite(by_cell,file.path(out,"reproduce_cells.tsv"),sep="\t")
by_cell[,share:=n/readable]
shifts <- dcast(by_cell,pair+cell~genotype,value.var="share")
shifts[,effect:=log2(mut/ctrl)]
selected <- c("active__up","active__none","active__invariant","active__down","quiet_inter__up",
              "quiet_genic__up","flank__up","ub_other__up","flank__none","ub_other__none","ub_other__invariant")
effects <- dcast(shifts[cell %in% selected],pair~cell,value.var="effect")
effects[, excess_up_minus_none:=active__up-active__none]
effects[, excess_up_minus_invariant:=active__up-active__invariant]
overall <- cbind(data.table(pair="mean"),effects[,lapply(.SD,mean),.SDcols=setdiff(names(effects),"pair")])
result <- rbind(effects,overall,use.names=TRUE)
print(result[,.(pair,active__up,active__none,active__invariant,excess_up_minus_none)])
write_precise(result,file.path(out,"reproduce_pair_effects.tsv"))

# 23a.3  Separate the historical baseline from the all-pair correction ----
# The original matching audit preceded the lab BAM correction. Although
# all 24 P12 count tables changed, only the four control H3K27me3 columns
# enter this analysis. The adult pair measurement above is unchanged.
p12 <- assay_ids(meta,"H3K27me3","P12","ctrl")
half <- vapply(p12,function(id)readRDS(file.path(base,"historical/segments",paste0(id,".rds"))),
               integer(nrow(segments)))
earlier_p12 <- segment_density(half,colSums(half),p12,segments$n_bins/all_bins*1e6)
active <- segments$lab==4L
active_index <- which(active)
classes <- list()
for (p in pairs) {
  pair <- paired_ids(meta,p)
  cat("Pair",p,pair$ctrl,pair$mut,pair$date,"\n")
  features <- segment_covariates(counts,depth,meta,segments,p,all_bins)
  features[,me3_ctrl_p12_half:=earlier_p12]
  info <- segments[active_index,.(seg,chrom,b0,b1,n_bins,ovl,acbit,element)]
  labels <- data.table(mut=counts[active_index,pair$mut],ctrl=counts[active_index,pair$ctrl],
                       depth_mut=depth[pair$mut],depth_ctrl=depth[pair$ctrl])
  profile <- cbind(info,labels,features[active_index])
  saveRDS(profile,file.path(out,"profiles",paste0("pair",p,".rds")))
  if (p==pairs[1L]) print(head(profile[ovl==1L,.(seg,chrom,b0,b1,ctrl,mut,ac_change,ub_change,
                                                 me3_ctrl_p12_half,me3_ctrl_p12)]))

  # Compare the half-fragment-offset per-segment measurements with
  # responses calculated after pooling all counts in the same class.
  fields <- c("ac_ctrl","ac_change","ub_ctrl","ub_change","me3_ctrl_adult_other",
              "me3_ctrl_p12","k4_ctrl","me3_ctrl_p12_half")
  for (category in c("quiet_inter","quiet_genic","flank","ub_other","active")) {
    for (called in c("up","none","invariant")) {
      use <- which(class_cell==category & overlay==called)
      weights <- segments$n_bins[use]
      average <- vapply(fields,function(key)weighted.mean(features[[key]][use],weights),numeric(1))
      ratio <- share_response(counts[use,pair$mut],counts[use,pair$ctrl],depth[pair$mut],depth[pair$ctrl])
      pool <- function(mark,group) {
        ids <- assay_ids(meta,mark,"adult",group,pair$date)
        mean(colSums(counts[use,ids,drop=FALSE])/depth[ids])
      }
      normal_ac <- pool("H3K27ac","ctrl")
      extra <- data.table(ac_change_aggregate=log2(pool("H3K27ac","mut")/normal_ac),
                          ub_change_aggregate=log2(pool("H2AK119ub","mut")/pool("H2AK119ub","ctrl")),
                          ac_ctrl_enrichment_aggregate=log2(normal_ac/(sum(weights)/all_bins)))
      classes[[paste(p,category,called)]] <- cbind(data.table(pair=p,cls=category,overlay=called,
           n_seg=length(use),bp=sum(weights)*50,me3_effect=ratio),as.data.table(as.list(average)),extra)
    }
  }
  # The sensitivity uses all other marks' dates. The same pair's H3K27me3
  # control still stays outside the adjustment unless requested in 23d.
  reduced <- segment_covariates(counts[active_index,],depth,meta,segments[active_index],p,all_bins,held_out=FALSE)
  reduced[,me3_ctrl_p12_half:=earlier_p12[active_index]]
  saveRDS(cbind(info,labels,reduced),file.path(out,"profiles",paste0("pair",p,"_all_adult.rds")))
  rm(features,reduced,profile)
  gc()
}
aggregate_classes <- rbindlist(classes)
write_precise(aggregate_classes[,!"me3_ctrl_p12_half"],file.path(out,"ubup_by_class.tsv"))
aggregate_classes[,me3_ctrl_p12:=me3_ctrl_p12_half]
write_precise(aggregate_classes[,!"me3_ctrl_p12_half"],file.path(out,"historical/ubup_by_class.tsv"))

# 23a.4  Do the two marks identify reliable changes in independent dates? ----
# Check both segment-level and territory-weighted correlations, then
# restrict to contiguous segments with at least a kilobase of support.
splits <- list(H2AK119ub=list(c("2023-09-27","2024-01-03"),c("2024-07-25","2025-05-14")),
               H3K27ac=list(c("2024-01-03","2025-04-01"),"2024-08-12"))
reliability <- list()
for (mark in names(splits)) {
  change <- lapply(splits[[mark]],function(days) {
    segment_shift(counts[active_index,],depth,assay_ids(meta,mark,"adult","mut",include=days),
                  assay_ids(meta,mark,"adult","ctrl",include=days))
  })
  spans <- segments$n_bins[active_index]
  for (rule in c("territory","unweighted","segments>=1kb")) {
    use <- if (rule=="segments>=1kb") spans>=20L else rep(TRUE,length(spans))
    weights <- if (rule=="territory") spans[use] else rep(1,sum(use))
    x <- change[[1]][use]
    y <- change[[2]][use]
    x <- x-weighted.mean(x,weights)
    y <- y-weighted.mean(y,weights)
    r <- sum(weights*x*y)/sqrt(sum(weights*x^2)*sum(weights*y^2))
    reliability[[paste(mark,rule)]] <- data.table(assay=mark,split1=paste(splits[[mark]][[1]],collapse=";"),
                     split2=paste(splits[[mark]][[2]],collapse=";"),weight=rule,r=r,n_seg=sum(use))
  }
}
reproducibility <- rbindlist(reliability)
print(reproducibility)
write_precise(reproducibility,file.path(out,"change_reliability.tsv"))
cat("Saved active-segment profiles and controls in",out,"\n")
