# 29_contacts/section_29p10_within_promoter_pairs.R
# Does one promoter have alternatives with different H3K27me3 changes?
# Unit    the highest and lowest scored partners of a single 5 kb promoter bin
# Inputs  29p07 full-precision signal table, including singly linked promoters
# Outputs 29_contacts/tables/ pif_selected_*, pif_checks_* and rank eligibility
# Working directory research/R
# Rscript 29_contacts/section_29p10_within_promoter_pairs.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_rankings.R")
comparison_fields <- c("distance","active","me3_c","me3_d","me3_a_d","me3_b_d","ac_c","ac_d","ub_d",
                       "atac_d","k36me2_d","ring_d","sum_d","e_me3_d")

# 29p10.1  Inspect a single promoter before selecting the extremes ----
# Chromosome 9 was removed in 29p05. Use the other 13 training
# chromosomes before the five reserved chromosomes and their union.
example <- partner_sites("training")
chosen <- example[panel=="P7" & cluster=="chr1_1297"]
print(chosen[,.(cluster,gene,partner,id,me3_d,ac_d,key)])
print(rank_partners(chosen,"me3_d"))

# 29p10.2  Rank within panel and physical promoter ----
# Each comparison is higher score versus lower score. For acetylation
# this means more positive change first. The direct comparison in 29p14
# reverses that order to ask about the larger loss.
for (group in scopes) {
  sites <- partner_sites(group)
  rankings <- memberships <- contrasts <- list()
  for (kind in panels) for (score_name in score_fields) {
    ranked <- rank_partners(sites[panel==kind],score_name)
    name <- paste(kind,score_name)
    rankings[[name]] <- cbind(panel=kind,score=score_name,ranked)
    selected <- ranked[keep==TRUE]
    h <- sites[selected$high]
    l <- sites[selected$low]
    stopifnot(identical(h$cluster,l$cluster),!any(h$id==l$id),all(abs(h$partner-l$partner)>=3L))
    memberships[[name]] <- cbind(h[,.(cluster,key,id)],l[,.(low_key=key,low_id=id)],
                                  panel=kind,score=score_name)
    # A partner can carry links to several promoters. Count distinct
    # sites separately from the number of independent choices.
    context <- data.table(panel=kind,score=score_name,n=nrow(h),
              nhigh=uniqueN(h$id),nlow=uniqueN(l$id),nchrom=uniqueN(h$chrom))
    differences <- lapply(comparison_fields,function(field) {
      high <- as.numeric(h[[field]])
      low <- as.numeric(l[[field]])
      measured <- is.finite(high) & is.finite(low)
      differences <- high[measured]-low[measured]
      data.table(feature=field,valid=sum(measured),high=mean(high[measured]),low=mean(low[measured]),
          high_gt=sum(differences>0),low_gt=sum(differences<0),difference=mean(differences))
    })
    contrasts[[name]] <- cbind(context,rbindlist(differences))
  }
  paired <- rbindlist(memberships)
  checks <- rbindlist(contrasts)
  print(checks[score=="me3_d" & feature %in% c("me3_d","ac_d","ub_d","distance")])
  saveRDS(rbindlist(rankings),file.path(p7_tables,paste0("pif_rankings_",group,".rds")))
  fwrite(paired,file.path(p7_tables,paste0("pif_selected_",group,".tsv.gz")),sep="\t")
  write_precise(checks,file.path(p7_tables,paste0("pif_checks_",group,".tsv.gz")))
  cat("Saved within-promoter memberships and measured contrasts for",group,"\n")
}
