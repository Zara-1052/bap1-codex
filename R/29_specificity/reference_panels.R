# 29_specificity/reference_panels.R
# Use public RNA counts across all 14 adult libraries to
# describe a local interval, independently of the IP signal.
source("29_polycomb/anchor_regions.R")
source("29_reference/chip_sources.R")
source("shared/decimal_input.R")
specific_root <- "29_specificity/tables"
primary_marks <- c("k36me3","k36me2","me3","ac","ub","ring","k4","k27me1","atac")
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
adult <- catalog[stage=="adult" & mark %in% primary_marks]
names_all <- adult$track
stopifnot(length(names_all)==76L,!anyDuplicated(names_all))
profile_ids <- function(antibody,group) {
  adult[mark==antibody & condition==group & role %in% c("primary","reference"),track]
}
lab_values <- function(d,mark,group) {
  ids <- profile_ids(mark,group)
  stopifnot(length(ids)>0L)
  as.matrix(d[,..ids])
}
lab_pair <- function(d,mark) {
  a <- lab_values(d,mark,"ctrl")
  b <- lab_values(d,mark,"mut")
  stopifnot(identical(dim(a),dim(b)))
  out <- array(0,dim=c(nrow(a),2L,ncol(a)))
  out[,1L,] <- a
  out[,2L,] <- b
  out
}
# A missing bin does not imply no RNA. Retain original NA
# positions for starts and ends and require all center rows.
regional_counts <- function(d) {
  raw <- fread("34_regional/tables/rna_bin_counts.tsv.gz")
  qc <- fread("34_regional/tables/rna_bin_libraries.tsv")
  stopifnot(nrow(qc)==14L,!anyDuplicated(raw,by=c("chrom","start")))
  y <- as.matrix(raw[,qc$sample,with=FALSE])
  total <- rowSums(y)
  value <- sweep(y,2L,qc$effective,"/")*1e6
  out <- copy(d)
  for (field in c("start","center","end")) {
    p <- d[[field]]-as.integer(field=="end")
    grid <- data.table(chrom=d$chrom,start=(p%/%25000L)*25000L)
    j <- raw[grid,on=c("chrom","start"),which=TRUE]
    out[,(paste0("n_read_",field)):=total[j]]
    if (field=="center") middle <- j
  }
  stopifnot(!anyNA(middle))
  out[,n_read_max:=pmax(n_read_start,n_read_center,n_read_end,na.rm=TRUE)]
  out[,rna_ctrl:=rowMeans(value[middle,1:7])]
  out[,rna_mut:=rowMeans(value[middle,8:14])]
  out
}
gene_groups <- function(g) {
  a <- g[part=="TSS"]
  stopifnot(!anyDuplicated(a$landmark))
  high <- !is.na(a$wb_ctrl) & a$wb_ctrl>=1000
  low <- !is.na(a$wb_ctrl) & a$wb_ctrl<=25
  missing <- is.na(a$wb_ctrl)
  quiet <- missing & is.na(a$te_base) & a$n_read_max==0
  masks <- list(high_alone=high & a$alone,low_alone=low & a$alone,
                high=high,low=low,missing=missing,quiet=quiet)
  lapply(masks,function(flag)a$landmark[which(flag)])
}
quiet_groups <- function(d) {
  select <- d$alone & !d$normal_ac & !d$epi_ac & !d$epi_ac_mut
  list(all=rep(TRUE,nrow(d)),noncoding_quiet=select,quiet_14=select & d$n_read_max<=14,
       quiet_zero=select & d$n_read_max==0,
       quiet_zero_p60=select & d$n_read_max==0 & d$also_P60 & !d$P12_ac)
}
# Preserve the original float32 storage step when taking a
# four-bin average of normalized track heights.
mean_four <- function(a,b,c,d) float32(float32(float32(a+b)+c)+d)/4
group_sites <- function() {
  panel <- fread("29_joint/tables/joint_sites_all.tsv.gz")
  calls <- fread("29_raw/tables/ring_events.tsv")
  raw <- as.data.table(read_panel("ub","local"))
  i <- match(as.integer(sub("^ub_","",panel$landmark)),raw$row)
  stopifnot(!anyNA(i),all(panel$chrom==raw$chrom[i]),all(panel$center==raw$center[i]))
  d <- cbind(panel[,.(landmark,chrom,center,relative_new,cross,early,k36,ref_mut,ref_ctrl)],
              raw[i,..names_all])
  d[,held:=chrom %in% heldout]
  d[,ring_gain:=landmark %in% calls[ring_gain==TRUE,landmark]]
  d[,reproducible:=landmark %in% calls[reproducible==TRUE,landmark]]
  d[,tag:=fcase(reproducible & relative_new,"both",reproducible,"ring_only",
                relative_new,"new_only",default="other")]
  d
}
