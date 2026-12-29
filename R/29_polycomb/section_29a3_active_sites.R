# 29_polycomb/section_29a3_active_sites.R
# Which H2AK119ub gains fall at active sites without a control H3K27me3 peak?
# Unit    A valid H2AK119ub summit, its full peak and an independent 4,001 bp measurement window.
# Inputs  03a full peaks, 03b local signals, 34 RNA bins, 29c04 masks and control consensuses.
# Outputs 29_polycomb/tables/eligibility/ all summit decisions, rejected examples and active-site roster.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a3_active_sites.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/eligibility"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
files <- anchor_paths()
masks <- readRDS("29_coding/tables/masks.rds")
peaks <- fread("03_regions/tables/ub.tsv.gz")
local <- as.data.table(read_panel("ub","local"))
pc <- fread("03_regions/tables/adult_pc1.tsv.gz")
rna <- readRDS("34_regional/tables/rna25_coverage.rds")
lengths <- fread("04_reference/tables/sequence.tsv")

# 29a3.1  Make the full peak and the measurement site explicit ----
# Row is zero-based in the autosomal assay table. The laboratory
# source row is one-based in the unfiltered report. A missing or
# duplicated summit has no local measurement in the common panels.
peaks[,row:=.I-1L]
d <- peaks[local$row+1L]
stopifnot(all(d$source_row==local$source_row),all(d$valid_summit),
          all(d$center==local$center),all(d$center-2000L==local$start),
          all(d$center+2001L==local$end),!anyDuplicated(d$row))
d[,landmark:=paste0("ub_",row)]
d[,held:=chrom %in% heldout]
d[,clear4k:=clear_of_masks(local,masks)]
d[,eligible:=clean & clear4k]
point <- centered_region(d,0L)
for (label in c("epi_ac","epi_me3","epi_me3_mut"))
  d[,(label):=touching(point,read_intervals(files[label]))>0L]
d[,active:=eligible & direction=="gain" & epi_ac]
d[,ncg:=local$ncg]
ac <- primary_tracks("ac","ctrl")
d[,ac_c:=float32(rowMeans(log2(1+as.matrix(local[,ac,with=FALSE]))))]
print(d[,.(n=.N,active=sum(active),no_me3=sum(active & !epi_me3)),by=held])
write_precise(peaks[!d,on="row"],file.path(out,"invalid_summits.tsv.gz"))

# 29a3.2  The balancing design also needs information on each flank ----
# Keep complete clean 1 kb tiles. Within each direction the 11-50 kb
# ring must retain at least 70% of its 40 requested positions. The
# summit tile is 0, so a flank begins eleven *tile centres* away.
availability <- function(chr) {
  n <- lengths[chrom==chr,length]%/%1000L
  grid <- data.table(chrom=chr,start=(seq_len(n)-1L)*1000L,end=seq_len(n)*1000L)
  prefix <- c(0L,cumsum(clear_of_masks(grid,masks)))
  before <- function(i) prefix[pmin(n,pmax(i,0L))+1L]
  tile <- d[chrom==chr,center]%/%1000L
  data.table(row=d[chrom==chr,row],left=before(tile-10L)-before(tile-50L),
             right=before(tile+51L)-before(tile+11L))
}
flanks <- rbindlist(lapply(autos,availability))
d <- merge(d,flanks,by="row",sort=FALSE)
d[,adequate:=pmin(left,right)>=.7*40L]
d[,bin:=(center%/%25000L)*25000L]
pc <- pc[clean==TRUE & is.finite(wt) & is.finite(delta)]
rna <- rna[is.finite(cov_mean) & is.finite(cov_change)]
# Chromosome positions can be stored as integer or double. Join the
# numeric columns themselves to keep 23000000 and 2.3e+07 identical.
stopifnot(!anyDuplicated(pc,by=c("chrom","start")),!anyDuplicated(rna,by=c("chrom","start")))
position <- d[,.(chrom,start=bin)]
d[,pc_present:=!is.na(pc[position,on=c("chrom","start"),which=TRUE])]
d[,rna_present:=!is.na(rna[position,on=c("chrom","start"),which=TRUE])]

# 29a3.3  Apply the common-support condition before fitting any model ----
# Common DNA requires at least one CpG measured in all 16 pools.
# The adult PC1 and RNA covariates must both be available. The
# mutant H3K27me3 call remains a readout and cannot select the sites.
d[,candidate:=active & adequate & !epi_me3 & ncg>0L & pc_present & rna_present]
d[,reason:=fcase(!eligible,"masked",direction!="gain","no gain",!epi_ac,"outside H3K27ac",
       !adequate,"missing flank",epi_me3,"control H3K27me3",ncg==0L,"no common CpG",
       !pc_present,"missing PC1",!rna_present,"missing RNA",default="eligible")]
stopifnot(all(d$candidate==(d$reason=="eligible")))
print(d[,.N,by=reason])
print(d[candidate==TRUE,.(n=.N,new=sum(epi_me3_mut)),by=held])
print(head(d[reason=="missing PC1",.(landmark,chrom,center,bin)]))
write_precise(d,file.path(out,"decisions.tsv.gz"))
write_precise(d[candidate==TRUE],file.path(out,"active_sites.tsv.gz"))
saveRDS(d,file.path(out,"summits.rds"))
cat("Saved",sum(d$candidate),"active-site IDs and all exclusions in",out,"\n")
