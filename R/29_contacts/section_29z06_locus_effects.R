# 29_contacts/section_29z06_locus_effects.R
# Do the Zic contacts weaken in mutants, and is that attenuation specific to adult mice?
# Unit    a per-library contact measurement for each Zic-region contrast
# Inputs  29z05 local library measures, separated by normalization and window
# Outputs 29_contacts/tables/ zic_contact_effects.tsv, zic_contact_interactions.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z06_locus_effects.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_contrasts.R")
contacts <- fread(file.path(p7_tables,"zic_contact_libraries.tsv.gz"))
estimands <- c("oe","log_oe","log_preference","log_fixed_bait")

# 29z06.1  Start with a single adult comparison ----
# Each mouse contributes one mean O/E. On the log scale a zero
# contrast indicates equal geometric mean contact strengths.
example <- contacts[age=="adult" & scheme=="ice" & anchor=="Zic_TSS" &
                    partner=="P7_90698" & flank==1L][match(contact_samples,sample)]
print(example[,.(sample,nvalid,n_raw,oe,log_oe,log_preference,log_fixed_bait)])
y <- example$log_oe
print(contact_contrast(y))
# The two-sided allocation rank includes the observed labels and
# their complement. The 20 assignments cannot resolve a P below .1.
randomizations <- data.table(mutants=apply(allocations,1,function(i) paste(contact_samples[i],collapse=",")),
                            delta=2*rowMeans(matrix(y[allocations],ncol=3L))-2*mean(y))
write_precise(randomizations,file.path(p7_tables,"zic_label_example.tsv"))

# 29z06.2  Repeat within each age at both widths ----
# log_preference controls for distance, moving both bins. The fixed
# bait comparison instead keeps the first endpoint at its original bin.
by_age <- contacts[,{
  order_sample <- match(contact_samples,sample)
  stopifnot(.N==6L,!anyNA(order_sample),uniqueN(nvalid)==1L,uniqueN(npix)==1L)
  observed <- .SD[order_sample]
  estimates <- lapply(estimands,function(k)as.list(contact_contrast(observed[[k]])))
  cbind(data.table(estimand=estimands,nvalid=nvalid[1],npix=npix[1],
                   mean_pixels_raw_sum=mean(n_raw),min_pixels_raw_sum=min(n_raw)),
        rbindlist(estimates))
},by=.(age,scheme,anchor,partner,flank)]
setnames(by_age,"rank_p","label_rank")
print(by_age[scheme=="ice" & anchor=="Zic_TSS" & flank==1L & estimand=="log_oe",
             .(age,partner,control,mutant,effect,low,high,label_rank)])
write_precise(by_age,file.path(p7_tables,"zic_contact_effects.tsv"))

# 29z06.3  Estimate the adult-minus-P13 change directly ----
# The groups are distinct by age. A significant interval at only
# one age cannot by itself establish that the effects differ.
ordered <- as.vector(outer(contact_samples,age_levels,paste))
interaction <- contacts[,{
  order_age <- match(ordered,paste(sample,age))
  stopifnot(.N==12L,!anyNA(order_age))
  observed <- .SD[order_age]
  rbindlist(lapply(estimands[-1],function(k) {
    y <- matrix(observed[[k]],nrow=2L,byrow=TRUE)
    delta <- contact_ages(y)
    data.table(estimand=k,early=delta["early_effect"],adult=delta["adult_effect"],
               interaction=delta["difference"],low=delta["difference_low"],high=delta["difference_high"])
  }))
},by=.(scheme,anchor,partner,flank)]
write_precise(interaction,file.path(p7_tables,"zic_contact_interactions.tsv"))
cat(sprintf("Saved %d age-specific estimates and %d interactions in %s\n",
            nrow(by_age),nrow(interaction),p7_tables))
