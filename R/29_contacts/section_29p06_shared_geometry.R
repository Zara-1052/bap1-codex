# 29_contacts/section_29p06_shared_geometry.R
# Can each contact and its shifted controls be measured in both ages and all normalizations?
# Unit    one ordered promoter–partner pair and six controls of each kind
# Inputs  29p05 fixed-range pairs and 32h validity masks
# Outputs 29_contacts/tables/ pif_geometry.rds, pif_flow.tsv and exact control assignments
# Working directory research/R
# Rscript 29_contacts/section_29p06_shared_geometry.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_controls.R")
fixed <- readRDS(file.path(p7_tables,"pif_fixed_range.rds"))
modes <- c("same","bait","partner")
eligible <- lapply(common_bins(),complete_bins)
cat(sum(unlist(eligible)),"bins have complete shared neighborhoods\n")

# 29p06.1  Count valid shifts for each promoter and partner ----
# The central 3 × 3 must be fully usable. A shifted comparison
# requires three eligible distance controls and two controls of
# each single-end type. Keep all 18 masks for inspection.
assignments <- list()
for (chr in unique(fixed$chrom)) {
  index <- which(fixed$chrom==chr)
  x <- fixed[index]
  valid <- eligible[[chr]]
  fixed[index,usable:=valid[x$bait+1L] & valid[x$partner+1L]]
  for (mode in modes) {
    control <- shifted_pairs(x,valid,mode)
    fixed[index,(paste0("n_",mode)):=as.integer(rowSums(control$keep))]
    assignments[[paste(chr,mode)]] <- data.table(panel=rep(x$panel,length(shifts)),
       interaction_ID=rep(x$interaction_ID,length(shifts)),control=mode,
       shift=rep(shifts,each=nrow(x)),bin1=as.vector(control$a),bin2=as.vector(control$b),
       eligible=as.vector(control$keep))
  }
}
fixed[,complete:=usable & n_same>=3L & n_bait>=2L & n_partner>=2L]
print(fixed[,.N,by=.(panel,usable,complete)])
fwrite(rbindlist(assignments),file.path(p7_tables,"pif_shifted_pairs.tsv.gz"),sep="\t")

# 29p06.2  Remove repeated and overlapping partner windows ----
# A physical promoter bin can have several TSSs. Within a panel
# compare that bin only once per partner and order by P7 accessibility
# or control acetylation before greedily retaining disjoint windows.
ordered <- fixed[complete==TRUE][order(panel,cluster,-priority,center,interaction_ID)]
ordered[,first_at_bin:=!duplicated(ordered,by=c("panel","cluster","partner"))]
candidates <- ordered[first_at_bin==TRUE]
candidates[,disjoint:=disjoint_bins(partner),by=.(panel,cluster)]
use <- candidates[disjoint==TRUE][order(panel,chrom,bait,partner)]
use[,multiple:=.N>=2L,by=.(panel,cluster)]
use[,key:=paste(chrom,bait,partner,sep="_")]
stopifnot(all(use[,all(diff(partner)>=3L),by=.(panel,cluster)]$V1),
          !anyDuplicated(use,by=c("panel","cluster","partner")))
print(head(use[multiple==TRUE,.(panel,cluster,gene,interaction_ID,bait,partner,priority)]))
fixed[,first_at_bin:=FALSE]
fixed[ordered,on=.(panel,interaction_ID),first_at_bin:=i.first_at_bin]
fixed[,c("disjoint","multiple"):=list(FALSE,FALSE)]
fixed[use,on=.(panel,interaction_ID),c("disjoint","multiple"):=.(TRUE,i.multiple)]
stages <- c("fixed_range","complete","disjoint","multiple")
flow <- rbindlist(lapply(stages,function(step) {
  fixed[get(step)==TRUE,.(step=step,pairs=.N,promoters=uniqueN(cluster),sites=uniqueN(id),
        chromosomes=uniqueN(chrom),gene_names=uniqueN(gene),ties=sum(multiple_tss),active=sum(active)),
        by=.(panel,scope)]
}))
flow <- flow[order(panel,scope=="holdout",match(step,stages))]
print(flow)
fwrite(flow,file.path(p7_tables,"pif_flow.tsv"),sep="\t")
saveRDS(fixed,file.path(p7_tables,"pif_all_decisions.rds"))
saveRDS(use,file.path(p7_tables,"pif_geometry.rds"))
saveRDS(eligible,file.path(p7_tables,"pif_complete_grids.rds"))
cat("Saved every eligibility decision and 3 × 3 pair selection in",p7_tables,"\n")
