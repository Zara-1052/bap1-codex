# 29_contacts/section_29z03_p7_regions.R
# Which P7 fragments contact the Zic baits and which 5 kb pairs test those contacts?
# Unit    a distinct P7 fragment, its neighborhood and a candidate lab bin pair
# Inputs  29p02 gene starts and interactions, 29j06 acquired peaks, 32h common map masks
# Outputs 29_contacts/tables/ zic_regions_p7.tsv, zic_bins.rds, zic_focal.tsv and zic_controls.tsv.gz
# Working directory research/R
# Rscript 29_contacts/section_29z03_p7_regions.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_grid.R")
genes <- fread(file.path(p7_tables,"zic_region_genes.tsv"))
contacts <- fread(file.path(p7_tables,"zic_riegman.tsv"),na.strings="NA")
acquired <- fread("29_joint/tables/acquired_peaks.tsv")
max_gap_bp <- 1000L
separation_bp <- c(20000L,1000000L)

# 29z03.1  Name the candidate bins before checking mutant contacts ----
# The neighboring promoter baits have overlapping gene annotations.
# Use both TSS bins for the principal test, with each separately
# available for a later sensitivity analysis.
starts <- setNames(genes$tss,genes$name)
zic <- starts[c("Zic4","Zic1")]
new <- acquired[match(c("ub_1912","ub_2858"),landmark)]
stopifnot(all(zic==c(91362412L,91365809L)),all(new$center==c(91405758L,91409943L)),
          all(contacts$bait_Zic1 | contacts$bait_Zic4),
          !any(contacts$pif_peakA | contacts$pif_peakB))
positions <- list(Zic_TSS=zic,Gm29478_TSS=starts["Gm29478"],summits=new$center,
                  Gm28703_TSS=starts["Gm28703"],ABC_90693=90693310L,
                  PIF_91548=91548721L,Gm31409_TSS=starts["Gm31409"])
bins <- lapply(positions,function(x) unique(as.integer(x%/%map_res)))
stopifnot(length(bins$summits)==1L,length(bins$Zic_TSS)==2L)
print(data.table(landmark=new$landmark,center=new$center,bin=new$center%/%map_res))

# 29z03.2  Merge neighboring fragments only for defining the region ----
# A short gap can connect a group. The contributing lab bins still
# have to touch a published fragment. Nearby fragments sharing a bin
# should never give that bin multiple votes in a region.
fragments <- unique(contacts[,.(pif_start,pif_end,active)])[order(pif_start)]
stopifnot(!anyDuplicated(fragments,by=c("pif_start","pif_end")))
fragments[,cluster:=cumsum(pif_start>shift(pif_end,fill=-max_gap_bp-1L)+max_gap_bp)]
fragment_bins <- function(left,right) {
  unique(unlist(Map(seq.int,left%/%map_res,(right-1L)%/%map_res)))
}
regions <- fragments[,{
  first <- min(pif_start)
  last <- max(pif_end)
  members <- fragment_bins(pif_start,pif_end)
  distance <- min(abs(outer(members,bins$Zic_TSS,"-")))*map_res
  .(region=paste0("P7_",(first+last)%/%2000L),start=first,end=last,n_fragments=.N,n_marked=sum(active),
    first_bin=min(members)*map_res,last_bin_end=(max(members)+1L)*map_res,n_bins=length(members),
    min_distance_bp=distance,tested=distance>=separation_bp[1] & distance<=separation_bp[2])
},by=cluster]
print(regions)
fwrite(regions[,!"cluster"],file.path(p7_tables,"zic_regions_p7.tsv"),sep="\t")
fwrite(fragments,file.path(p7_tables,"zic_fragments_p7.tsv"),sep="\t")
eligible <- regions[tested==TRUE]
zones <- setNames(lapply(eligible$cluster,function(i) {
  members <- fragments[cluster==i]
  fragment_bins(members$pif_start,members$pif_end)
}),eligible$region)

# 29z03.3  Define the observed endpoints and the two local controls ----
# The final six single-TSS comparisons address the later question
# about promoter identity. Keep them separate from joint-bait effects.
comparisons <- rbind(
  data.table(anchor="Zic_TSS",partner=c(names(zones),setdiff(names(bins),"Zic_TSS"))),
  data.table(anchor=c("summits","Gm29478_TSS","ABC_90693"),partner=c("PIF_91548","PIF_91548","Gm28703_TSS")),
  data.table(anchor="Gm29478_TSS",partner=names(zones)))
comparisons[,analysis:="initial"]
alternatives <- data.table(anchor=rep(c("Zic4","Zic1"),each=3L),
                           partner=rep(c("P7_90698","P7_91130","P7_91957"),2L),
                           analysis="single_TSS")
comparisons <- rbind(comparisons,alternatives)
regions_bins <- c(bins,zones,list(Zic4=bins$Zic_TSS[1],Zic1=bins$Zic_TSS[2]))
valid <- common_bins()[["chr9"]]
cat(sprintf("Shared assay support in %d of %d chromosome 9 bins\n",sum(valid),length(valid)))
# At width zero use the bins themselves. At width one include each
# adjacent bin. Deduplicate neighborhoods before forming their product.
neighbors <- function(x,flank) sort(unique(as.vector(outer(x,-flank:flank,"+"))))
focal <- controls <- list()
for (i in seq_len(nrow(comparisons))) for (pad in 0:1) {
  pair <- comparisons[i]
  a <- neighbors(regions_bins[[pair$anchor]],pad)
  b <- neighbors(regions_bins[[pair$partner]],pad)
  origin <- data.table(bin1=rep(a,each=length(b)),bin2=rep(b,length(a)))
  origin[,pixel:=seq_len(.N)]
  stopifnot(all(abs(origin$bin1-origin$bin2)>=2L))
  origin[,visible:=valid[bin1+1L] & valid[bin2+1L]]
  shifted <- origin[rep(seq_len(nrow(origin)),each=length(shifts))]
  shifted[,offset:=rep(shifts,nrow(origin))]
  shifted[,other:=bin2+offset]
  shifted[,same:=valid[bin1+offset+1L] & valid[other+1L]]
  # With the promoter fixed, exclude any moved partner in the tested
  # region and require at least 20 kb separation from the promoter.
  shifted[,fixed:=valid[bin1+1L] & valid[other+1L] & abs(other-bin1)>=4L & !other %in% b]
  support <- shifted[,.(n_same=sum(same),n_fixed=sum(fixed)),by=pixel]
  origin <- merge(origin,support,by="pixel")
  origin[,use:=visible & n_same>=3L]
  stopifnot(any(origin$use),all(origin$n_fixed[origin$use]>0L))
  if (pair$analysis=="single_TSS") stopifnot(all(origin$use))
  name <- paste(i,pad)
  focal[[name]] <- cbind(pair,flank=pad,origin)
  controls[[name]] <- cbind(pair,flank=pad,shifted)
}
focal <- rbindlist(focal)
controls <- rbindlist(controls)
print(focal[anchor=="Zic_TSS" & flank==1L,.(pixels=.N,included=sum(use)),by=partner])
saveRDS(list(sets=regions_bins,valid=valid),file.path(p7_tables,"zic_bins.rds"))
fwrite(focal,file.path(p7_tables,"zic_focal.tsv"),sep="\t")
fwrite(controls,file.path(p7_tables,"zic_controls.tsv.gz"),sep="\t")
cat("Saved P7 regions and observed plus shifted bin pairs in",p7_tables,"\n")
