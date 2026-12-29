# 62_mixture_critique/section_62n2_deposited_sum.R
# Can adding the authors' 5hmC and 5mC tracks recover the BS-only percentages?
# Unit    A strand-specific record or a dyad covered on both strands and at both ages.
# Inputs  62n offset tracks, 62l BS-only counts, 62a pool percentages and 62d ranks.
# Outputs 62_mixture_critique/tables/{geo_checked,geo_panels,geo_summary}.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62n2_deposited_sum.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/developmental_profiles.R")
deposited <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"laas_selected.rds"))$counts
dyads <- readRDS(file.path(out,"dyads.rds"))
windows <- readRDS(file.path(out,"windows.rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
ranks <- read.delim(file.path(out,"ranks.tsv.gz"))
ages <- c("P7","P21")

# 1. At offsets zero and one, pair hmCG and mCG on the same strand.
# Keep zero measurements distinct from missing calls. Show the frequency
# of impossible sums above 100% before any window averaging.
hm <- deposited[,paste0(ages,"_h"),c("0","1")]
m <- deposited[,paste0(ages,"_m"),c("0","1")]
total <- hm+m
bs <- measured_percent(counts[,,"modified"],counts[,,"depth"])
deep <- rowSums(counts[,,"depth"]>=5L)==2L
shared <- deep & apply(is.finite(total),1,all)
diagnostics <- list()
for (j in 1:2) {
  available_h <- is.finite(hm[,j,])
  available_m <- is.finite(m[,j,])
  paired <- available_h & available_m
  include <- deep & rowSums(paired)==2L
  added <- rowMeans(total[include,j,])
  raw <- bs[include,j]
  diagnostics[[j]] <- data.frame(age=ages[j],dyads=length(deep),measured_h=sum(available_h),
    measured_m=sum(available_m),paired_strand=sum(paired),negatives=sum(hm[,j,]<0,na.rm=TRUE),
    zeros=sum(hm[,j,]==0,na.rm=TRUE),h_without_m=sum(available_h & !paired),
    above_100=sum(total[,j,]>100+1e-5,na.rm=TRUE),both_strands_BS5=sum(include),
    shared_both_ages=sum(shared),added=mean(added),BS=mean(raw),mean_difference=mean(added-raw),
    median_abs_difference=median(abs(added-raw)),correlation=cor(added,raw))
}
diagnostics <- do.call(rbind,diagnostics)
print(diagnostics)
write_precise(diagnostics,file.path(out,"geo_checked.tsv"))

# 2. Compare panel values where all four deposited tracks and both
# BS-only depths are informative. This support is much smaller than 62l.
joined <- window_means(dyads$index,cbind(bs,(total[,,1]+total[,,2])/2,dyads$stored),shared)
members <- ranked_members(windows,ranks)
series <- list()
for (code in screens) for (arm in c("A","B")) for (pct in c(100,10)) {
  selected <- choose_fraction(members[[paste(code,arm)]],pct)
  i <- selected[joined$n[selected]>0]
  values <- colMeans(joined$means[i,,drop=FALSE])
  ctrl <- screen_pools(libraries,code,"adult","control")
  mut <- screen_pools(libraries,code,"adult","mutant")
  series[[length(series)+1L]] <- data.frame(screen=code,arm=arm,pct=pct,windows=length(i),
    dyads=sum(joined$n[i]),BS_P7=values[1],BS_P21=values[2],sum_P7=values[3],sum_P21=values[4],
    control=mean(values[4L+ctrl]),mutant=mean(values[4L+mut]),row.names=NULL)
}
results <- do.call(rbind,series)
write_precise(results,file.path(out,"geo_panels.tsv"))
# The first historical printout attempted to average text screen names.
# Here only measurement columns enter the reported means.
summary <- aggregate(results[setdiff(names(results),c("screen","arm","pct"))],results[c("arm","pct")],mean)
print(summary)
write_precise(summary,file.path(out,"geo_summary.tsv"))
cat("Saved the deposited-track sensitivity to",out,"\n")
