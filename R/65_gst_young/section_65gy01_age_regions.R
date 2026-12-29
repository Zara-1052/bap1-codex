# 65_gst_young/section_65gy01_age_regions.R
# Are adult and developmental genotype tests defined on the same GST peaks?
# Unit    An adult, P13 or P12 peak, or a connected union of these intervals.
# Inputs  65ga01 labels, three unrecentered or summit DiffBind reports, 04a lengths.
# Outputs 65_gst_young/tables/ regions_{adult,p13,p12,union}.rds, union_links.tsv.gz,
#         archived_runs.tsv, adult_regions_plus_whole.saf and p13_windows.saf.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_young/section_65gy01_age_regions.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("65_gst_runs/input_tables.R")
dir.create(young_tables,showWarnings=FALSE,recursive=TRUE)
release <- c(adult="aug",p13="p13",p12="p12")
sizes <- read.delim("04_reference/tables/sequence.tsv")

# 1. Preserve the one-based closed coordinates for the independent
# read-count files. For the fragment analysis use the equivalent
# autosomal half-open intervals [a,b), keeping the source row number.
as_saf <- function(d) {
  stopifnot(!anyDuplicated(peak_key(d)))
  data.frame(GeneID=peak_key(d),Chr=d$seqnames,Start=d$start,End=d$end,Strand="+")
}
sheets <- regions <- list()
for (age in names(release)) {
  d <- read_results(release[[age]])
  sig <- d$FDR<threshold
  auto <- d$seqnames %in% autosomes
  chroms <- unique(d$seqnames)
  sheets[[age]] <- data.frame(run=age,n_regions=nrow(d),n_aut=sum(auto),
    width_median=median(d$width),width_min=min(d$width),width_max=max(d$width),min_fdr=min(d$FDR),
    calls=sum(sig),up=sum(sig & d$Fold>0),down=sum(sig & d$Fold<0),calls_aut=sum(sig & auto),
    up_aut=sum(sig & auto & d$Fold>0),down_aut=sum(sig & auto & d$Fold<0),
    chroms=paste(chroms[order(nchar(chroms),chroms,method="radix")],collapse=","))
  d$source_row <- seq_len(nrow(d))
  q <- d %>% filter(auto) %>% transmute(chrom=seqnames,a=start-1L,b=end,Conc,Conc_mut,
         Conc_ctrl,Fold,p.value,FDR,source_row) %>% arrange(chrom,a)
  q$rid <- paste0(age,"_",seq_len(nrow(q))-1L)
  regions[[age]] <- q
  saveRDS(q,file.path(young_tables,paste0("regions_",age,".rds")))
  if (age=="adult") adult_saf <- as_saf(d)
  if (age=="p13") p13_saf <- as_saf(d[auto,])
}
description <- bind_rows(sheets)
print(description)
write_precise(description,file.path(young_tables,"archived_runs.tsv"))

# 2. Merge overlapping and directly adjacent intervals. Store every
# source link. A union may have both an adult gain and an adult loss.
all <- bind_rows(regions,.id="age")
gr <- GRanges(all$chrom,IRanges(all$a+1L,all$b))
connected <- reduce(gr,min.gapwidth=1L)
u <- data.frame(chrom=as.character(seqnames(connected)),a=start(connected)-1L,b=end(connected))
idx <- order(u$chrom,u$a,method="radix")
u <- u[idx,]
u$rid <- paste0("union_",seq_len(nrow(u))-1L)
link <- findOverlaps(gr,connected[idx],type="within")
stopifnot(identical(queryHits(link),seq_len(nrow(all))))
membership <- data.frame(union=u$rid[subjectHits(link)],source=all$rid)
for (age in names(release)) u[[paste0("in_",age)]] <- u$rid %in% membership$union[all$age==age]
sig <- all$age=="adult" & all$FDR<threshold
u$adult_sig_up <- u$rid %in% membership$union[sig & all$Fold>0]
u$adult_sig_down <- u$rid %in% membership$union[sig & all$Fold<0]
print(with(u,table(in_adult,in_p13,in_p12)))
print(with(u,table(adult_sig_up,adult_sig_down)))
print(head(membership))
saveRDS(u,file.path(young_tables,"regions_union.rds"))
write_precise(membership,file.path(young_tables,"union_links.tsv.gz"))

# 3. The independent verification counted reads in all adult windows
# and on entire chromosomes. This denominator intentionally omits Y.
ch <- c(autosomes,"chrX")
whole <- data.frame(GeneID=paste0("WHOLE_",ch),Chr=ch,Start=1L,End=sizes$length[match(ch,sizes$chrom)],Strand="+")
stopifnot(!anyNA(whole),all(p13_saf$Chr %in% autosomes))
write.table(rbind(adult_saf,whole),file.path(young_tables,"adult_regions_plus_whole.saf"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(p13_saf,file.path(young_tables,"p13_windows.saf"),sep="\t",row.names=FALSE,quote=FALSE)
cat("Saved",nrow(u),"union intervals and both independent SAFs in",young_tables,"\n")
