# 29_contacts/section_29p13_large_changes.R
# Does a larger measured mark change predict a stronger contact response on reserved chromosomes?
# Unit    a promoter whose chosen partner crosses a training threshold
# Inputs  29p07 site scores, 29p08 library contacts and 29p10 ordered promoter pairs
# Outputs 29_contacts/tables/ pif_large_* estimates, matched sites and omissions
# Working directory research/R
# Rscript 29_contacts/section_29p13_large_changes.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_subsets.R")
maps <- contact_measurements()
screen <- c("me3_d","ac_d","ub_d")
covariates <- c("me3_d","ub_d","ac_d","atac_d","ring_d","pc_d","k36me2_d")

# 29p13.1  Name the exploratory screens before applying them outside training ----
# The threshold is on the chosen partner's own mutant-minus-control
# log2(1 + signal) change. It is not the difference of the partners.
large_changes <- function(top,mark) {
  switch(mark,
    me3_d=list(gt1=top$me3_d>1,gt1_ac_loss=top$me3_d>1 & top$ac_d< -0.5,
               gt1_ub_gain=top$me3_d>1 & top$ub_d>0.5,gt1_Ring=top$me3_d>1 & top$ring_d>0.5),
    ac_d=list(lower_than_m1=top$ac_d< -1,lower_than_m05=top$ac_d< -0.5),
    ub_d=list(greater_than_05=top$ub_d>0.5))
}
training <- partner_sites("training")
example <- rank_partners(training[panel=="P7"],"ac_d")[keep==TRUE]
loss <- large_changes(training[example$low],"ac_d")
print(table(ac_below_minus_half=loss$lower_than_m05))
print(example[loss$lower_than_m05][1:4])

# 29p13.2  Keep regional covariate summaries separate from the actual pair contrast ----
# The higher/lower fields here refer to numerator and denominator.
# For acetylation that numerator is the partner with greater loss.
describe <- function(x,y) {
  row <- list()
  for (label in covariates) {
    average <- if (label=="pc_d") function(v) mean(v,na.rm=TRUE) else mean_float32
    row[[paste0(label,"_high")]] <- average(x[[label]])
    row[[paste0(label,"_low")]] <- average(y[[label]])
  }
  as.data.table(row)
}
for (group in scopes) {
  d <- partner_sites(group)
  ranked <- readRDS(file.path(p7_tables,paste0("pif_rankings_",group,".rds")))
  ice <- contact_matrix(d,maps,"ice")
  raw <- contact_matrix(d,maps,"raw")
  estimates <- memberships <- omissions <- list()
  for (kind in panels) for (feature in screen) {
    choices <- ranked[panel==kind & score==feature & keep==TRUE]
    chosen <- if (feature=="ac_d") choices$low else choices$high
    other <- if (feature=="ac_d") choices$high else choices$low
    tests <- large_changes(d[chosen],feature)
    for (label in names(tests)) {
      keep <- tests[[label]]
      i <- chosen[keep]
      j <- other[keep]
      context <- data.table(panel=kind,score=feature,subset=label,n_total=length(chosen),
                     n=length(i),n_chrom=uniqueN(d$chrom[i]),n_sites=uniqueN(d$id[i]))
      id <- paste(kind,feature,label)
      memberships[[id]] <- data.table(panel=kind,score=feature,subset=label,cluster=d$cluster[chosen],
               numerator=d$key[chosen],denominator=d$key[other],included=keep)
      if (!length(i)) {
        estimates[[id]] <- cbind(context,method="none",readout="none")
        next
      }
      context <- cbind(context,describe(d[i],d[j]))
      for (method in c("ice","raw")) {
        contact_values <- if (method=="ice") ice else raw
        results <- oriented_estimates(contact_values,i,j,d$chrom[i])
        by_age <- age_and_region(results$scores,results$omitted)
        name <- paste(id,method)
        estimates[[name]] <- cbind(context,method=method,by_age)
        omissions[[name]] <- results
      }
    }
  }
  report <- rbindlist(estimates,fill=TRUE)
  print(report[method=="ice" & readout=="oe",.(panel,score,subset,n,n_chrom,early_effect,adult_effect,adult_low,adult_high)])
  write_precise(report,file.path(p7_tables,paste0("pif_large_",group,".tsv.gz")))
  fwrite(rbindlist(memberships),file.path(p7_tables,paste0("pif_large_keys_",group,".tsv.gz")),sep="\t")
  saveRDS(omissions,file.path(p7_tables,paste0("pif_large_fits_",group,".rds")))
  cat("Saved thresholded comparisons for",group,"\n")
}
