# 29_contacts/section_29p11_partner_effects.R
# Does the promoter partner with a larger H3K27me3 increase lose more contacts on average?
# Unit    a within-promoter choice in one Hi-C library, with chromosome omissions
# Inputs  29p07–08 physical measurements and 29p10 pair assignments
# Outputs 29_contacts/tables/ pif_library_*, pif_pairs_*, every omission and library estimate
# Working directory research/R
# Rscript 29_contacts/section_29p11_partner_effects.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_scores.R")
contacts <- contact_measurements()

# 29p11.1  Follow the training H3K27me3 comparison through all six libraries ----
# For one promoter take its larger H3K27me3 change as the numerator.
# One library contributes one log2 ratio of arithmetic partner means.
# A common multiplicative change at both partners cancels.
training <- partner_sites("training")
ice <- contact_matrix(training,contacts,"ice")
pairs <- rank_partners(training[panel=="P7"],"me3_d")[keep==TRUE]
high <- ice[pairs$high,"oe","adult",]
low <- ice[pairs$low,"oe","adult",]
library_scores <- log2(colMeans(high)/colMeans(low))
print(rbind(higher_me3=colMeans(high),lower_me3=colMeans(low),log2_ratio=library_scores))
print(contact_contrast(library_scores))

# 29p11.2  Estimate each local-control comparison and its influence by chromosome ----
# For each omission rebuild the two means, including the denominator.
# Omitting a genomic chromosome does not omit a library. The resulting
# interval addresses a different uncertainty from the six-library test.
compare_maps <- function(d,ranked,values) {
  keep <- ranked[keep==TRUE]
  high <- values[keep$high,,,,drop=FALSE]
  low <- values[keep$low,,,,drop=FALSE]
  chrom <- d$chrom[keep$high]
  stopifnot(identical(chrom,d$chrom[keep$low]),identical(d$cluster[keep$high],keep$cluster))
  full <- ranked_contact(high,low)
  chromosomes <- sort(unique(chrom),method="radix")
  deleted <- array(NA_real_,c(length(chromosomes),length(readouts),2L),
                   dimnames=list(chromosomes,readouts,age_levels))
  for (chr in chromosomes) {
    include <- chrom!=chr
    partial <- ranked_contact(high[include,,,,drop=FALSE],low[include,,,,drop=FALSE])
    deleted[chr,,] <- contact_differences(partial$contrast)
  }
  estimates <- age_and_region(full$contrast,deleted)
  data <- rbindlist(lapply(channels,function(label) {
    d <- data.table(readout=label,age=rep(age_levels,each=6L),sample=rep(contact_samples,2L))
    d[,high:=as.vector(t(full$high[label,,]))]
    d[,low:=as.vector(t(full$low[label,,]))]
    d[,log_ratio:=as.vector(t(full$contrast[label,,]))]
    d
  }))
  list(summary=estimates,libraries=data,ratios=full$contrast,omitted=deleted)
}

# 29p11.3  Retain the split and pooled chromosome results separately ----
# Only H3K27me3 rankings were evaluated with all three normalizations.
# Additional mark comparisons used ICE. The sign for H3K27ac here
# points toward the higher score, before 29p14 reverses its direction.
for (group in scopes) {
  sites <- partner_sites(group)
  orderings <- readRDS(file.path(p7_tables,paste0("pif_rankings_",group,".rds")))
  arrays <- setNames(lapply(map_schemes,function(method) contact_matrix(sites,contacts,method)),map_schemes)
  comparisons <- libraries <- recorded <- list()
  for (kind in panels) for (marker in score_fields) {
    selected <- orderings[panel==kind & score==marker & keep==TRUE]
    n <- nrow(selected)
    methods <- if (startsWith(marker,"me3_")) map_schemes else "ice"
    for (scheme in methods) {
      context <- data.table(panel=kind,score=marker,n=n,nhigh=uniqueN(sites$id[selected$high]),
        nlow=uniqueN(sites$id[selected$low]),nchrom=uniqueN(sites$chrom[selected$high]),method=scheme)
      result <- compare_maps(sites,selected,arrays[[scheme]])
      id <- paste(kind,marker,scheme)
      comparisons[[id]] <- cbind(context,result$summary)
      libraries[[id]] <- cbind(context,result$libraries)
      recorded[[id]] <- result[c("ratios","omitted")]
    }
  }
  effects <- rbindlist(comparisons)
  print(effects[score=="me3_d" & method=="ice",
           .(panel,n,readout,early_effect,adult_effect,adult_low,adult_high,jack_adult_low,jack_adult_high)])
  write_precise(effects,file.path(p7_tables,paste0("pif_pairs_",group,".tsv.gz")))
  write_precise(rbindlist(libraries),file.path(p7_tables,paste0("pif_library_",group,".tsv.gz")))
  saveRDS(recorded,file.path(p7_tables,paste0("pif_omissions_",group,".rds")))
  cat("Saved ranking effects and omissions for",group,"\n")
}
