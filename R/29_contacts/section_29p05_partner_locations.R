# 29_contacts/section_29p05_partner_locations.R
# Which P7 contacts have a coding promoter and an independently measurable partner?
# Unit    a published interaction, a possible coding TSS and a summit inside the partner
# Inputs  29p01 capture contacts, 03a coding genes, 42b–c atlas, 29j01 active gains
# Outputs 29_contacts/tables/ eligible P7 and ubiquitin pairs, alternate sites and TSS assignments
# Working directory research/R
# Rscript 29_contacts/section_29p05_partner_locations.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_grid.R")
source("29_joint/relative_acquisition.R")
genes <- fread("03_regions/tables/genes.tsv.gz",na.strings="NA")
calls <- readRDS(file.path(p7_tables,"p7_contacts.rds"))
atlas <- as.data.table(readRDS("42_lineage/tables/anchors.rds"))
measured <- as.data.table(readRDS("42_lineage/tables/gc_cpm.rds"))
ubiquitin <- joint_sites()
range_bp <- c(50000L,1000000L)
reserved <- c("chr3","chr7","chr11","chr15","chr19")

# 29p05.1  Assign coding TSSs independently of the submitted bait names ----
# Exclude chromosome 9 because the Zic example motivated the question.
# Several promoters can occupy one restriction fragment. Choose the
# TSS closest to the midpoint, then the gene symbol in byte order.
eligible <- calls[bait_chrom %in% autos & bait_chrom!="chr9"]
baits <- unique(eligible[,.(chrom=bait_chrom,start=bait_start,end=bait_end)])
starts <- genes[,.(chrom,start=tss,end=tss+1L)]
stopifnot(all(genes$gene_type=="protein_coding"))
hit <- matches(baits,starts)
options <- cbind(baits[hit$i],genes[hit$j,.(tss,gene=name,gene_id)])
options[,multiple_tss:=.N>1L,by=.(chrom,start,end)]
options[,twice_distance:=abs(start+end-2L*tss)]
setorder(options,chrom,start,end,twice_distance,gene)
options[,representative:=!duplicated(options,by=c("chrom","start","end"))]
print(head(options[multiple_tss==TRUE]))
chosen <- options[representative==TRUE]
index <- chosen[eligible,on=.(chrom=bait_chrom,start=bait_start,end=bait_end),which=TRUE]
unmatched <- eligible[is.na(index),.(interaction_ID,bait_position,active)]
matched <- cbind(eligible[!is.na(index)],chosen[index[!is.na(index)],.(tss,multiple_tss,gene)])
matched[,chrom:=bait_chrom]
matched[,bait:=tss%/%map_res]
stopifnot(!anyDuplicated(matched$interaction_ID),nrow(matched)+nrow(unmatched)==nrow(eligible))
cat(sprintf("%d of %d contacts have a coding start, including %d of %d marked\n",
            nrow(matched),nrow(eligible),sum(matched$active),sum(eligible$active)))
fwrite(unmatched,file.path(p7_tables,"p7_no_coding_start.tsv.gz"),sep="\t")
fwrite(options,file.path(p7_tables,"p7_coding_tss.tsv.gz"),sep="\t")

# 29p05.2  Define the two panels without consulting a lab Hi-C contrast ----
# Primary panel. Require the partner to have the three P7 marks.
# Its representative site is the most accessible clean atlas center
# with nonzero mean CPM over four postnatal granule-progenitor libraries.
stopifnot(identical(atlas$order,measured$order),all(atlas$order==seq_len(nrow(atlas))-1L))
libraries <- grep(":GCP_postnatal$",names(measured),value=TRUE)
stopifnot(length(libraries)==4L)
print(libraries)
mean_cpm <- rowMeans(measured[,..libraries])
atlas[,accessibility:=mean_cpm]
accessible <- atlas[clean & accessibility>0,.(chrom,center,id=order,priority=accessibility,
                                              accessibility,distance_tss=tss_distance,cgi,distal)]
# Secondary panel. All P7 partners are eligible. Rank active 29j01
# H2AK119ub gains within a fragment by control H3K27ac instead.
gains <- ubiquitin[,.(chrom,center,id=row,priority=ac_c,accessibility=NA_real_,
                      distance_tss=tss_dist,cgi,distal=tss_dist>2000L & !cgi)]
print(table(usable=atlas$clean & atlas$accessibility>0))
cat(nrow(gains),"potential summit-centered partners\n")

# 29p05.3  Include the left boundary and exclude the right boundary ----
# One summit may supply coordinates for several different baits.
# Keep exactly one center per published interaction. At equal priority,
# the leftmost center receives the link.
place_partners <- function(links,sites) {
  pif <- links[,.(chrom,start=pif_start,end=pif_end)]
  point <- sites[,.(chrom,start=center,end=center+1L)]
  hit <- matches(pif,point)
  d <- cbind(links[hit$i,.(chrom,bait_start,bait_end,pif_start,pif_end,active,interaction_ID,
                           tss,multiple_tss,gene,bait)],sites[hit$j,!"chrom"])
  stopifnot(all(d$center>=d$pif_start & d$center<d$pif_end))
  setorder(d,interaction_ID,-priority,center)
  d[,representative:=!duplicated(interaction_ID)]
  d[,partner:=center%/%map_res]
  d[,right:=partner>bait]
  d[,distance:=abs(partner-bait)*map_res]
  d[,cluster:=paste(chrom,bait,sep="_")]
  d[,scope:=ifelse(chrom %in% reserved,"holdout","training")]
  d[,fixed_range:=representative & between(distance,range_bp[1],range_bp[2])]
  d
}
p7 <- place_partners(matched[active==TRUE],accessible)
ub <- place_partners(matched,gains)
candidates <- rbindlist(list(P7=p7,ub=ub),idcol="panel")
print(candidates[,.(possibilities=.N,interactions=sum(representative),
                 in_range=sum(fixed_range)),by=.(panel,scope)])
selected <- candidates[fixed_range==TRUE]
stopifnot(!anyDuplicated(selected,by=c("panel","interaction_ID")))
saveRDS(candidates,file.path(p7_tables,"pif_possible.rds"))
saveRDS(selected,file.path(p7_tables,"pif_fixed_range.rds"))
cat("Saved within-fragment choices and eligible 5 kb endpoints in",p7_tables,"\n")
