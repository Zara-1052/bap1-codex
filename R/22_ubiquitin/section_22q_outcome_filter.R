# 22_ubiquitin/section_22q_outcome_filter.R
# Does excluding all DiffBind peaks create the distance gradient in quiet
# DNA? Contrast outcome-conditioned and unrestricted measurements.
# Unit: one 50 bp bin and the mean log2 share change per collection date.
# Inputs: 22a–d bins, midpoint counts, 22j variant cells and 24c2 depths.
# Outputs: tables/sensitivity/audit/ counts, effects and a separate
# midpoint recount by distance from H3K27ac.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22q_outcome_filter.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
root <- overlay_root
out <- file.path(root,"sensitivity/audit")
dir.create(out,showWarnings=FALSE)
ac <- read_bed("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
source <- fread(file.path(root,"sensitivity/variant_counts.tsv.gz"))[mapping=="lab"]
region <- decode_counts(fread(file.path(root,"variant_territory.tsv"))[scheme=="main"])
meta <- fread("24_scale/tables/trace/library_stats.tsv",colClasses=list(character="collection_date"))
meta[,genotype:=fifelse(grepl("Mut",public_name),"mut","ctrl")]
setnames(meta,"collection_date","date")
ids <- meta$srr
example <- decode_counts(source[scheme=="main" & variant=="q30_dedup"])
depth <- setNames(meta$n_readable_mid,ids)
stopifnot(all(class_shares(example)$depth[ids]==depth))

# 22q.1  Hold the denominator fixed while varying the peak exclusion ----
# The full adult consensus was estimated from both genotypes. Removing
# all tested peaks can remove a subset with an especially strong gain.
# Save zeros for missing cells and leave their log share undefined.
choose <- function(x,code,restriction) {
  keep <- x$lab==code
  switch(restriction,all_ovl=keep,ovl0_only=keep & x$ovl==0L,
         ovl_nonzero_only=keep & x$ovl!=0L,ovl_up_only=keep & x$ovl==1L)
}
summaries <- support <- list()
for (class_id in 0:1) {
  for (rule in c("all_ovl","ovl0_only","ovl_nonzero_only","ovl_up_only")) {
    selected <- example[choose(example,class_id,rule)]
    annotation <- region[choose(region,class_id,rule)]
    stopifnot(nrow(selected)>0L,nrow(annotation)>0L)
    raw <- count_matrix(selected,distance_levels[selected$dac+1L],distance_levels,ids)
    shares <- raw/depth
    shares[shares==0] <- NA_real_
    shift <- date_shifts(shares,meta)
    label <- class_names[class_id+1L]
    area <- vapply(0:11,function(i)sum(annotation$bins[annotation$dac==i])*50/1e6,numeric(1))
    key <- paste(label,rule)
    support[[key]] <- cbind(cls=label,restriction=rule,srr=ids,readable=depth,as.data.table(raw))
    long <- melt(shift,id.vars=c("date","n_ctrl","n_mut"),variable.name="distance",
                 value.name="log2_mut_ctrl",variable.factor=FALSE)
    long[,territory_mb:=area[match(distance,distance_levels)]]
    summaries[[key]] <- cbind(cls=label,restriction=rule,long)
  }
}
effects <- rbindlist(summaries)
restriction <- effects[,.(mean_over_dates=mean(log2_mut_ctrl,na.rm=TRUE),
      n_dates_negative=sum(log2_mut_ctrl<0,na.rm=TRUE)),by=.(cls,restriction,distance,territory_mb)]
print(restriction[cls=="quiet_inter" & distance %in% c("5-10kb",">500kb")])
write_precise(effects,file.path(out,"restricted_dates.tsv"))
write_precise(rbindlist(support),file.path(out,"restricted_counts.tsv"))
write_precise(restriction,file.path(out,"restricted_distance.tsv"))

# 22q.2  Independently recalculate the seven supported quiet distances ----
# Use the nearest boundary of the merged intervals, measuring from the
# bin center and including exact distance ties in the nearer stratum.
# Recount the original MAPQ-30 midpoint files without reading 22b's code.
cuts <- c(0L,5000L,10000L,20000L,50000L,100000L,200000L,500000L)
strata <- c("<=5kb",distance_levels[6:12])
counts <- list()
for (chr in mouse_autosomes) {
  bins <- readRDS(file.path(root,"labels",paste0(chr,".rds")))
  a <- ac[chrom==chr]
  merged <- IRanges::reduce(IRanges::IRanges(a$start+1L,a$end))
  begin <- IRanges::start(merged)-1L
  end <- IRanges::end(merged)
  index <- which(bins$lab==0L)
  pos <- (index-1L)*50L+25L
  q <- findInterval(pos,begin)
  before <- pos-end[pmax(q,1L)]
  after <- begin[pmin(q+1L,length(begin))]-pos
  before[q==0L] <- Inf
  after[q==length(begin)] <- Inf
  distance <- pmin(pmax(0,before),after)
  group <- findInterval(distance,cuts,left.open=TRUE)
  stopifnot(all(group>=1L))
  tested <- bins$ovl[index]>0L
  for (srr in ids) {
    mid <- readRDS(file.path("22_ubiquitin/tables/midpoints",paste0(srr,"_",chr,".rds")))[index]
    for (contrast in c("all","noDiffBind")) {
      take <- if (contrast=="all") rep(TRUE,length(group)) else !tested
      territory <- tabulate(group[take],nbins=length(strata))
      totals <- rowsum(matrix(mid[take],ncol=1L),group[take],reorder=FALSE)
      n <- integer(length(strata))
      n[as.integer(rownames(totals))] <- totals[,1L]
      counts[[paste(chr,srr,contrast)]] <- data.table(chrom=chr,srr,restriction=contrast,distance=strata,territory,n)
    }
  }
}
observations <- rbindlist(counts)
totals <- observations[,.(bins=sum(territory),counts=sum(n)),by=.(srr,restriction,distance)]
totals[meta,on="srr",c("date","genotype","depth"):=list(i.date,i.genotype,i.n_readable_mid)]
totals[,share:=counts/depth]
totals[counts==0L,share:=NA_real_]
dates <- totals[,.(territory_Mb=bins[1L]*50/1e6,
       effect=mean(log2(share[genotype=="mut"]))-mean(log2(share[genotype=="ctrl"]))),
       by=.(restriction,distance,date)]
setorder(dates,restriction,distance,date)
write_precise(observations,file.path(out,"independent_by_chromosome.tsv.gz"))
write_precise(dates,file.path(out,"independent_dates.tsv"))

# 22q.3  Recompute expression, distance, read-filter and flank comparisons ----
# Rebuild each library numerator from the full integer code before
# forming a mean within genotype. The tier-2 signal is a share. The
# other summaries are differences from pooled genic and intergenic quiet.
per_date <- function(d,lab,numerator,denominator=NULL,label) {
  library_total <- d[lab!=7L,.(depth=sum(count)),by=srr]
  num <- d[numerator,.(a=sum(count)),by=srr]
  if (is.null(denominator)) b <- library_total[,.(srr,b=depth)]
  else b <- d[denominator,.(b=sum(count)),by=srr]
  data <- merge(merge(num,b,by="srr"),meta[,.(srr,date,genotype)],by="srr")
  stopifnot(nrow(data)==length(ids))
  data[,.(quantity=label,effect=mean(log2(a[genotype=="mut"]/b[genotype=="mut"]))-
         mean(log2(a[genotype=="ctrl"]/b[genotype=="ctrl"]))),by=date]
}
rows <- list()
base <- source[scheme=="main" & variant=="q30_dedup"]
label <- base$code%%8L
tier <- (base$code%/%384L)%%6L
distance <- (base$code%/%32L)%%12L
rows$tier <- per_date(base,label,label==1L & tier==2L,label="silent quiet gene bodies (tierN 2)")
for (j in 5:11) {
  name <- paste("me3_only - quiet at",sub("kb$","",distance_levels[j+1L]),"kb")
  rows[[name]] <- per_date(base,label,label==6L & distance==j,label %in% 0:1 & distance==j,name)
}
for (rule in sort(unique(source$variant))) {
  d <- source[scheme=="main" & variant==rule]
  code <- d$code%%8L
  rows[[rule]] <- per_date(d,code,code==6L,code %in% 0:1,paste0("filter ",rule,": me3_only - quiet"))
}
flank <- source[scheme=="flank" & variant=="q30_dedup"]
for (radius in c(2L,20L)) {
  code <- if (radius==2L) flank$code%%8L else flank$code%/%8L
  name <- paste0("flank ",radius," kb: me3_only - quiet")
  rows[[name]] <- per_date(flank,code,code==6L,code %in% 0:1,name)
}
audit <- rbindlist(rows)[order(quantity,date)]
print(audit[,.(mean_over_dates=mean(effect)),by=quantity])
write_precise(audit,file.path(out,"sensitivity_dates.tsv"))
cat("Saved outcome restrictions and sensitivity recount in",out,"\n")
