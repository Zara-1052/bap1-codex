# 29_takei/section_29t17b_granule_K36.R
# Do sites with larger laboratory H3K36me2 responses share a normal image signature?
# Unit    A shared 200 kb image region with the mass of all enrolled sites.
# Inputs  29h timing weights, 29t14a sites and 29t17a supported granule profiles.
# Outputs 29_takei/tables/transfer/ takei_granule_weights.tsv.gz,
#         takei_granule_k36.tsv and takei_granule_k36_differences.tsv.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t17b_granule_K36.R

library(data.table)
setDTthreads(1L)
source("29_takei/granule_comparisons.R")
out <- transfer
bins <- fread(file.path(out,"granule_eligibility.tsv"))[shared==TRUE]
sites <- image_sites("median","all")
initial <- as.data.table(tsv_decimal("29_timing/tables/timing_weights.tsv.gz"))
weights <- initial[population=="primary" & rule=="base"]
groups <- granule_profiles(bins$bin_id)
stopifnot(!anyDuplicated(weights$landmark),all(abs(c(sum(weights$upper),sum(weights$lower))-1)<1e-8))

# 29t17b.1  Collapse the original site weights within a shared bin ----
# Imaging values repeat when several summits fall in the same region.
# Keep the total original weight in each region, then renormalize each
# arm over the remaining regions. Bins without summits have zero mass.
assigned <- sites[bin_id %in% bins$bin_id]
j <- match(assigned$landmark,weights$landmark)
stopifnot(!anyNA(j))
assigned[,upper:=weights$upper[j]]
assigned[,lower:=weights$lower[j]]
by_region <- assigned[,.(upper=sum(upper),lower=sum(lower)),by=bin_id]
index <- match(bins$bin_id,by_region$bin_id)
high <- fcoalesce(by_region$upper[index],0)
low <- fcoalesce(by_region$lower[index],0)
retained <- c(sum(high),sum(low))
h <- high/retained[1L]
l <- low/retained[2L]
cat(nrow(assigned),"sites in",nrow(by_region),"regions. Upper and lower retention",retained,"\n")
write_precise(data.table(bin_id=bins$bin_id,upper=h,lower=l),file.path(out,"takei_granule_weights.tsv.gz"))

# 29t17b.2  Measure the separation in regional SD within each mouse and label ----
# A shared chromosome sample preserves covariance when comparing
# group 1 with group 0. Standardize on all eligible regions, including
# those without a selected summit.
draws <- chromosome_draws(bins$chrom)
total <- chromosome_totals(cbind(h,l),bins$chrom,draws)
stopifnot(min(total)>0)
effects <- differences <- list()
for (method in names(summaries)) {
  estimates <- list()
  for (name in names(groups)) {
    x <- groups[[name]]
    z <- granule_z(profile_matrix(x,method),method)
    average <- crossprod(cbind(h,l),z)
    boot <- chromosome_totals(z*h,bins$chrom,draws)/total[,1L]-
            chromosome_totals(z*l,bins$chrom,draws)/total[,2L]
    limits <- apply(boot,2L,quantile,c(.025,.975),names=FALSE)
    delta <- average[1L,]-average[2L,]
    estimates[[name]] <- list(delta=delta,boot=boot)
    effects[[length(effects)+1L]] <- data.table(summary=method,rep=x$rep[1L],leiden=x$leiden[1L],
       marker=primary_channels,n_sites=nrow(assigned),n_bins=nrow(by_region),positive_weight_bins=sum(h+l>0),
       retained_upper=retained[1L],retained_lower=retained[2L],upper=average[1L,],lower=average[2L,],
       delta=delta,chr_low=limits[1L,],chr_high=limits[2L,])
  }
  for (r in 1:2) {
    first <- estimates[[paste(r,0L)]]
    second <- estimates[[paste(r,1L)]]
    limits <- apply(second$boot-first$boot,2L,quantile,c(.025,.975),names=FALSE)
    differences[[length(differences)+1L]] <- data.table(summary=method,rep=r,marker=primary_channels,
         cluster_1_minus_0=second$delta-first$delta,chr_low=limits[1L,],chr_high=limits[2L,])
  }
}
results <- rbindlist(effects)
print(results[summary=="median" & marker=="H3K27me2",.(rep,leiden,delta,chr_low,chr_high)])
print(rbindlist(differences)[summary=="median" & marker=="H3K27me2"])
write_precise(results,file.path(out,"takei_granule_k36.tsv"))
write_precise(rbindlist(differences),file.path(out,"takei_granule_k36_differences.tsv"))
cat("Saved",nrow(results),"individual granule comparisons in",out,"\n")
