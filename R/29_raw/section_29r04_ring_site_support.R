# 29_raw/section_29r04_ring_site_support.R
# At the 54 H3K27me3 acquisitions, how many sites independently support a RING1B response?
# Unit    one summit and each RING1B call at its base or within the centered 4,001 bp
# Inputs  29j01 event labels, 29c11 RING1B counts, 03a calls and 29_contacts event annotation
# Outputs 29_raw/tables/ ring_site_support.tsv.gz, acquired sites, overlaps, denominators and CPM arrays
# From research/R in mariner_env run
# Rscript 29_raw/section_29r04_ring_site_support.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
source("29_polycomb/landmark_signals.R")
out <- raw_root
d <- joint_sites()
panel <- fragment_panel("ring",d)
# Repeat the tabular handoff before reading the small peak FDRs.
ring <- as.data.table(tsv_decimal("03_regions/tables/ring.tsv.gz"))
annotations <- fread(annotation_path,na.strings=c("NA",""),check.names=FALSE)
peaks <- read_intervals(anchor_paths()["epi_me3_mut"])
stopifnot(all(d$relative_new==d$epi_me3_mut),sum(d$relative_new)==54L,
          identical(panel$key$key,paste0("Ring1B",rep(c("ctrl","mut"),each=4),1:4)),
          all((panel$key$rep==4L)==(panel$key$role=="earlier_batch")))

# 29r04.1  Separate the earlier pair from the three primary pairs ----
# Divide by each rule's autosomal depth. The baseline adjustment
# uses the mean of log2(CPM + 0.25). The response below instead
# takes log2 of a ratio of arithmetic means plus 0.25.
values <- setNames(lapply(modes,function(method) {
  raw <- panel$counts[[paste0(method,"_local")]]
  sweep(raw*1e6,2L,panel$depth[[method]],"/")
}),modes)
logged <- historical_log(values$map30+.25)
d[,earlier_ctrl:=logged[,4L]]
d[,primary_ctrl:=ordered_mean(logged[,1:3])]
d[,earlier_mut:=logged[,8L]]
d[,primary_mut:=ordered_mean(logged[,5:7])]
print(values$map30[1:3,])
print(d[1:3,.(landmark,relative_new,primary_ctrl,primary_mut,earlier_ctrl,earlier_mut)])

# 29r04.2  Separate direction, complete ordering and recurrence ----
# A strict positive requires every primary mutant to exceed every
# primary control and the earlier pair to have the same direction.
# An exact tie in either condition is neither positive nor negative.
ring_responses <- function(x) {
  a <- x[,1:3]
  b <- x[,5:7]
  cpm_c <- ordered_mean(a)
  cpm_m <- ordered_mean(b)
  above <- pmin(b[,1],b[,2],b[,3])>pmax(a[,1],a[,2],a[,3])
  below <- pmax(b[,1],b[,2],b[,3])<pmin(a[,1],a[,2],a[,3])
  earlier <- x[,8]>x[,4]
  data.table(C=cpm_c,M=cpm_m,LFC=historical_log((cpm_m+.25)/(cpm_c+.25)),
        plus=cpm_m>cpm_c,minus=cpm_m<cpm_c,all_positive=above,all_negative=below,
        earlier_gain=earlier,both_positive=cpm_m>cpm_c & earlier,both_negative=cpm_m<cpm_c & x[,8]<x[,4],
        both_strict=above & earlier)
}
for (method in names(values)) {
  x <- ring_responses(values[[method]])
  d[,(paste(method,names(x),sep="_")):=x]
}
print(d[,.(n=.N,positive=sum(map30_plus),separated=sum(map30_all_positive),
           repeated=sum(map30_both_strict)),by=relative_new])

# 29r04.3  Check the event multiplicity and annotate the same summits ----
# Keep a site's gene annotation separate from the evidence for
# a peak response. A summit can have no coding gene at its center.
links <- matches(centered_region(d[relative_new==TRUE],0L),peaks)
stopifnot(nrow(links)==sum(d$relative_new),!anyDuplicated(links$i),!anyDuplicated(links$j))
index <- match(d$landmark,annotations$landmark)
if (anyNA(index)) stop("Missing annotation at ",d$landmark[which(is.na(index))[1L]])
stopifnot(!anyDuplicated(annotations$landmark),all(d$chrom==annotations$chrom[index]),
          all(d$center==annotations$center[index]),all(d$relative_new==annotations$relative_new[index]))
labels <- c("nearest_name","nearest_type","all_name","all_gene_type","coding_body_names")
mapped <- annotations[index,..labels]
d[,(labels):=mapped]
write_precise(data.table(input=annotation_path,sha256=fingerprint(annotation_path),n=nrow(annotations)),
              file.path(out,"event_annotation_source.tsv"))

# 29r04.4  Count distinct overlaps as well as distinct peaks ----
# At the summit base the call flags must reproduce 29d1. A broader
# window can overlap additional peaks, including multiple directions.
clean <- ring[clean==TRUE]
stopifnot(all((clean$FDR<.05 & clean$Fold>0)==(clean$direction=="gain")))
records <- list()
for (width in c(1L,4001L)) {
  locations <- centered_region(d,(width-1L)%/%2L)
  hit <- matches(locations,clean)
  name <- if (width==1L) "exact" else "window"
  peaks_here <- clean[hit$j,.(start,end,center,source_row,Fold,FDR,direction)]
  setnames(peaks_here,paste0("ring_",names(peaks_here)))
  overlap <- cbind(d[hit$i,.(landmark,chrom,center,relative_new,ring_d,map30_LFC,me3_d,early,k36)],peaks_here)
  for (label in c("gain","loss","other")) {
    field <- paste(name,"ring",label,sep="_")
    present <- touching(locations,clean[direction==label])>0L
    d[,(field):=present]
    v <- overlap[ring_direction==label]
    eligible <- list(all=rep(TRUE,nrow(v)),new=v$relative_new,rest=!v$relative_new)
    for (group in names(eligible)) {
      y <- v[eligible[[group]]]
      records[[length(records)+1L]] <- data.table(group,window=width,direction=label,pairs=nrow(y),
             n_summits=uniqueN(y$landmark),n_ring_peaks=uniqueN(y$ring_source_row),
             clean_ring_peaks=sum(clean$direction==label),all_ring_peaks=sum(ring$direction==label))
    }
  }
  write_precise(overlap,file.path(out,paste0("ring_overlap_",name,".tsv.gz")))
}
stopifnot(identical(d$exact_ring_gain,d$ring_gain),identical(d$exact_ring_loss,d$ring_loss))
denominators <- rbindlist(records)
print(denominators[group=="new"])
write_precise(denominators,file.path(out,"ring_peak_denominators.tsv"))
fields <- c("landmark","chrom","center","all_name","all_gene_type","nearest_name","nearest_type",
   "coding_body_names","relative_new","early","k36","cross","ref_ctrl","ref_mut","me3_d","e_me3_d",
   "k36me2_d","ac_d","ub_d","ring_c","ring_m","ring_d","ring_touched","ring_gain","ring_loss",
   "window_ring_gain","window_ring_loss","earlier_ctrl","earlier_mut","primary_ctrl","primary_mut",
   grep("^(map30|unique|short|mono|long)_",names(d),value=TRUE))
support <- d[,..fields]
write_precise(support,file.path(out,"ring_site_support.tsv.gz"))
write_precise(support[relative_new==TRUE][order(-map30_LFC)],file.path(out,"ring_new_sites.tsv"))
saveRDS(list(sites=d,values=values),file.path(out,"ring_signals.rds"))
cat("Saved",nrow(support),"RING1B site profiles in",out,"\n")
