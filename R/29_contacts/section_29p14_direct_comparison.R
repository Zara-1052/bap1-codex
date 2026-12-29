# 29_contacts/section_29p14_direct_comparison.R
# Is contact loss greater when choosing by H3K27ac loss or by H3K27me3 gain?
# Unit    a promoter scorable by both marks in one lab Hi-C library
# Inputs  29p07 full and split H3K27ac scores, 29p08 ICE maps
# Outputs 29_contacts/tables/ pif_direct_*, pif_ac_splits_*, choices and all omissions
# Working directory research/R
# Rscript 29_contacts/section_29p14_direct_comparison.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_subsets.R")
contacts <- contact_measurements()
ac_splits <- fread(file.path(p7_tables,"pif_split_ac.tsv.gz"))
scores <- c("ac_d","ac_before","ac_after")
features <- c("ac_c","ac_d","ac_before","ac_after","baseline_before","baseline_after","me3_d","ub_d",
              "atac_d","ring_d","pc_d","sum_d","k36me2_d","distance","e_ac_d")
single <- c("ac_c","ac_d","me3_d","ub_d","atac_d","ring_d","sum_d","k36me2_d","e_ac_d")

# 29p14.1  Verify the two choices before looking at their contact effects ----
# The event is lower acetylation change or higher trimethylation change
# within the same promoter bin. Keep both possible comparators even
# when the marks nominate the same partner.
align_choices <- function(d,score) {
  ac <- rank_partners(d,score)
  me3 <- rank_partners(d,"me3_d")
  stopifnot(identical(ac$cluster,me3$cluster))
  data.table(cluster=ac$cluster,lower_ac=ac$low,higher_ac=ac$high,higher_me3=me3$high,lower_me3=me3$low,
             keep=ac$keep & me3$keep,ac_change=ac$low_score,me3_change=me3$high_score)
}
example <- partner_sites("training")
paired <- align_choices(example[panel=="P7"],"ac_d")[keep==TRUE]
print(paired[,.(promoters=.N,same=sum(lower_ac==higher_me3),opposite=sum(lower_ac==lower_me3))])
example_pair <- paired[lower_ac!=higher_me3][1]
print(example[cluster==example_pair$cluster & panel=="P7",.(cluster,key,ac_d,me3_d)])

# 29p14.2  Characterize the lower- and higher-acetylation partners ----
# Preserve the stored precision of each descriptive mean. PC1 and
# DNA may be missing, so require both measurements for that feature.
characterize <- function(chosen,other) {
  rbindlist(lapply(features,function(field) {
    a <- chosen[[field]]
    b <- other[[field]]
    valid <- is.finite(a+b)
    difference <- a[valid]-b[valid]
    average <- if (field %in% single) mean_float32 else mean
    if (field %in% single) difference <- float32(difference)
    data.table(feature=field,n_valid=sum(valid),lower_group=average(a[valid]),higher_group=average(b[valid]),
       n_lower=sum(a<b,na.rm=TRUE),n_higher=sum(a>b,na.rm=TRUE),difference=average(difference))
  }))
}

# 29p14.3  Subtract rankings inside each library and each omission ----
# A difference between two fitted effects cannot be judged by
# comparing their separate confidence intervals. The two rankings
# use the same maps, so contrast them before estimating uncertainty.
for (group in scopes) {
  d <- partner_sites(group)
  ac <- ac_splits[d,on=.(panel,key)]
  stopifnot(identical(ac$cluster,d$cluster),identical(ac$id,d$id))
  split_keys <- c("ac_before","ac_after","baseline_before","baseline_after")
  d[,(split_keys):=ac[,..split_keys]]
  ice <- contact_matrix(d,contacts,"ice")
  reports <- diagnostic <- memberships <- tails <- models <- list()
  for (kind in panels) for (score in scores) {
    x <- align_choices(d[panel==kind],score)
    sets <- list(all=x$keep,ac=x$keep & x$ac_change< -0.5,other=x$keep & x$ac_change>= -0.5,
                 me3=x$keep & x$me3_change>1)
    if (score!="ac_d") sets <- sets["ac"]
    for (label in names(sets)) {
      selected <- x[sets[[label]]]
      if (!nrow(selected)) next
      i <- selected$lower_ac
      j <- selected$higher_ac
      k <- selected$higher_me3
      l <- selected$lower_me3
      id <- paste(kind,score,label)
      memberships[[id]] <- data.table(panel=kind,score=score,subset=label,cluster=d$cluster[i],
         lower_ac=d$key[i],higher_ac=d$key[j],higher_me3=d$key[k],lower_me3=d$key[l],
         lower=d[[score]][i],higher=d[[score]][j])
      if (label=="ac") tails[[id]] <- memberships[[id]][,!"subset"]
      chrom <- d$chrom[i]
      context <- data.table(panel=kind,score=score,subset=label,n=length(i),
             n_chrom=uniqueN(chrom),n_sites=uniqueN(d$id[i]),same_choice=sum(i==k),
             different=sum(i!=k),opposite=sum(i==l))
      diagnostic[[id]] <- cbind(context,characterize(d[i],d[j]))
      ac_fit <- oriented_estimates(ice,i,j,chrom,direct=TRUE)
      me3_fit <- oriented_estimates(ice,k,l,chrom,direct=TRUE)
      difference <- list(scores=ac_fit$scores-me3_fit$scores,omitted=NULL)
      if (!is.null(ac_fit$omitted)) difference$omitted <- ac_fit$omitted-me3_fit$omitted
      comparison <- list(ac=ac_fit,me3=me3_fit,direct=difference)
      result <- rbindlist(lapply(comparison,function(fit) age_and_region(fit$scores,fit$omitted)),idcol="indicator")
      setcolorder(result,c("readout","indicator"))
      reports[[id]] <- cbind(context,result[order(match(readout,dimnames(ac_fit$scores)[[1]]))])
      models[[id]] <- comparison
    }
  }
  estimates <- rbindlist(reports,fill=TRUE)
  print(estimates[readout=="oe" & score=="ac_d" & panel=="P7",
      .(subset,indicator,n,same_choice,early_effect,adult_effect,adult_low,adult_high,jack_adult_low,jack_adult_high)])
  write_precise(estimates,file.path(p7_tables,paste0("pif_direct_",group,".tsv.gz")))
  write_precise(rbindlist(diagnostic),file.path(p7_tables,paste0("pif_ac_splits_",group,".tsv.gz")))
  write_precise(rbindlist(tails),file.path(p7_tables,paste0("pif_ac_choices_",group,".tsv.gz")))
  saveRDS(rbindlist(memberships),file.path(p7_tables,paste0("pif_all_choices_",group,".rds")))
  saveRDS(models,file.path(p7_tables,paste0("pif_direct_fits_",group,".rds")))
  cat("Saved direct ranking estimates and all paired choices for",group,"\n")
}
