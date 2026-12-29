# 25_assays/section_25v_temporal_sensitivity.R
# How much of the P12 effect and normal developmental change depends
# on depth, the pseudocount or reuse of adult controls?
# Unit: a selected class of adult H3K27ac peaks in a split of collection dates.
# Inputs: 22g corrected and historical count matrices, sample identities.
# Outputs: tables/revisions/ temporal profiles for all 36 assignments per
# release including shared-date placement, controls and alternate statistics.
# Working directory: research/R
# Rscript 25_assays/section_25v_temporal_sensitivity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
out <- "25_assays/tables/revisions"
root <- "22_ubiquitin/tables"
releases <- c(full=file.path(root,"temporal"),historical=file.path(root,"historical/temporal"))
shared_date <- "2024-01-03"
minimum <- 20L

# 25v.1  A ratio of sums gives the most deeply sequenced animals more weight ----
# The 22g estimate averaged contrasts across sites. Here first pool all
# selected counts, divide by the sum of readable denominators, and give
# the dates equal weight. A zero count needs no pseudocount within a
# nonempty group on this scale.
group_effect <- function(d,raw,sites) {
  totals <- colSums(raw[sites,d$name,drop=FALSE])
  z <- copy(d)
  z[,n:=totals[name]]
  summed <- z[,.(share=sum(n)/sum(readable_total)),by=.(date,genotype)]
  values <- dcast(summed,date~genotype,value.var="share")
  mean(log2(values$mut/values$ctrl))
}
groups <- omitted <- list()
for (release in names(releases)) {
  folder <- releases[release]
  m <- fread(file.path(folder,"libraries.tsv"),colClasses=list(character="date"))
  counts <- fread(file.path(folder,"peak_counts.tsv.gz"))
  raw <- as.matrix(counts[,m$name,with=FALSE])
  rownames(raw) <- counts$id
  normalization <- function(offset) sweep(raw+offset,2,m$readable_total,"/")*1e6
  cpm <- normalization(.5)
  alternate <- list(low=normalization(.1),high=normalization(2))
  ub_dates <- sort(unique(m[mark=="ub" & age=="adult",date]))
  ac_dates <- sort(unique(m[mark=="ac" & age=="adult",date]))
  early_ub <- select_libraries(m,"ub","P12")
  early_ac <- select_libraries(m,"ac","P12")
  eligible <- rowSums(raw[,select_libraries(m,"ub","adult")])>=60L &
              rowSums(raw[,select_libraries(m,"ac","adult")])>=60L
  sites <- data.table(p12_ub=genotype_effect(cpm,m,early_ub),p12_ac=genotype_effect(cpm,m,early_ac),
     ctrl_dev_ub=normal_development(cpm,m,"ub"),ctrl_dev_ac=normal_development(cpm,m,"ac"),
     p12_ub_pc0.1=genotype_effect(alternate$low,m,early_ub),p12_ac_pc0.1=genotype_effect(alternate$low,m,early_ac),
     p12_ub_pc2=genotype_effect(alternate$high,m,early_ub),p12_ac_pc2=genotype_effect(alternate$high,m,early_ac))

  # 25v.2  Compare independent controls to selection controls under each release ----
  # A January date appears in both marks. Opposite placement may induce
  # correlation across marks if the same animals were used. Keep this as
  # a sensitivity because the animal IDs are uncertain.
  for (su in combn(ub_dates,2,simplify=FALSE)) {
    for (sa in c(combn(ac_dates,1,simplify=FALSE),combn(ac_dates,2,simplify=FALSE))) {
      hu <- setdiff(ub_dates,su)
      ha <- setdiff(ac_dates,sa)
      adult_ub <- select_libraries(m,"ub","adult",hu)
      adult_ac <- select_libraries(m,"ac","adult",ha)
      selected_ub <- genotype_effect(cpm,m,select_libraries(m,"ub","adult",su))
      selected_ac <- genotype_effect(cpm,m,select_libraries(m,"ac","adult",sa))
      label <- element_groups(selected_ub,selected_ac,eligible)
      side <- if (xor(shared_date %in% su,shared_date %in% sa)) "opposite" else "same"
      values <- cbind(sites,data.table(
        adult_ub_heldout=genotype_effect(cpm,m,adult_ub),adult_ac_heldout=genotype_effect(cpm,m,adult_ac),
        ctrl_dev_ub_heldout_ctrls=normal_development(cpm,m,"ub",hu),
        ctrl_dev_ac_heldout_ctrls=normal_development(cpm,m,"ac",ha),
        ctrl_dev_ub_selection_ctrls=normal_development(cpm,m,"ub",su),
        ctrl_dev_ac_selection_ctrls=normal_development(cpm,m,"ac",sa)))
      for (g in group_names) {
        include <- which(label==g)
        desc <- data.table(version=release,ub_sel=paste(su,collapse="|"),ac_sel=paste(sa,collapse="|"),
                           group=g,n=length(include),shared_date_side=side)
        id <- paste(release,desc$ub_sel,desc$ac_sel,g)
        if (length(include)<minimum) {
          omitted[[id]] <- desc
          next
        }
        ratio <- function(ids) group_effect(m[name %in% ids],raw,include)
        pooled <- data.table(adult_ub_heldout_ros=ratio(adult_ub),adult_ac_heldout_ros=ratio(adult_ac),
                             p12_ub_ros=ratio(early_ub),p12_ac_ros=ratio(early_ac))
        groups[[id]] <- cbind(desc,values[include,lapply(.SD,mean)],pooled)
      }
    }
  }
}
effects <- rbindlist(groups)
write_precise(effects,file.path(out,"temporal_variants.tsv"))
write_precise(rbindlist(omitted),file.path(out,"small_groups.tsv"))
fields <- names(effects)[vapply(effects,is.numeric,TRUE)]
long <- melt(effects[,n:=as.numeric(n)],id.vars=c("version","group","shared_date_side"),measure.vars=fields,
             variable.name="quantity",variable.factor=FALSE)
summary <- long[,.(mean=mean(value),min=min(value),max=max(value),n_splits=.N),by=.(version,group,quantity)]
write_precise(summary,file.path(out,"temporal_variant_summary.tsv"))
shared <- long[group=="canonical_ubUp_acDown",.(n_splits=.N,mean=mean(value)),by=.(version,quantity,shared_date_side)]
write_precise(shared,file.path(out,"shared_date.tsv"))
# Compare fractions of the mean adult effect, not the mean of ratios.
percentage <- effects[group=="canonical_ubUp_acDown",
    .(ub=mean(p12_ub)/mean(adult_ub_heldout),ac=mean(p12_ac)/mean(adult_ac_heldout),
      ub_pooled=mean(p12_ub_ros)/mean(adult_ub_heldout_ros),ac_pooled=mean(p12_ac_ros)/mean(adult_ac_heldout_ros)),by=version]
print(percentage)
print(shared[quantity %in% c("p12_ub","p12_ac")])
write_precise(percentage,file.path(out,"p12_fraction_by_estimator.tsv"))
cat("Saved retained and omitted assignments under both estimates in",out,"\n")
