# 29_specificity/section_29sp05_reference_component.R
# How much signal in the K36 tracks could resemble H3K27me3 at RNA-poor positions?
# Unit    one adult K36 library measured against an independent half of the H3K27me3 profile
# Inputs  29sp04 common measurement sites and 29f01 P21 H3K27me3 accession pairs
# Outputs 29_specificity/tables/ specificity_empirical.tsv, quiet_deciles.tsv.gz and active_arms.rds
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp05_reference_component.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
out <- specific_root
d <- readRDS(file.path(out,"public_windows.rds"))
ip <- fread(file.path(public_root,"matlik_pairs.tsv"))[stage=="P21",ip]
halves <- list(A=1:2,B=3:4)
k36 <- c("k36me3","k36me2")

# 29sp05.1  Define tails from independent P21 IPs ----
# Use the five IP profiles after global tile scaling. The original
# empirical sensitivity selected strictly above or below the
# quantile. No adult K36 or H3K27 measurement enters this choice.
predictor <- rowMeans(as.matrix(d[,..ip]))
q <- quantile(predictor[d$quiet],c(.10,.90))
high <- d$quiet & predictor>q[2L]
low <- d$quiet & predictor<q[1L]
stopifnot(length(ip)==5L,min(sum(high),sum(low))>=140L)
tags <- cbind(d[,.(landmark,part,chrom,start,end,quiet)],predictor=predictor,high=high,low=low)
print(tags[quiet==TRUE,.(n=.N,lower=sum(low),higher=sum(high),minimum=min(predictor),maximum=max(predictor))])
write_precise(tags,file.path(out,"quiet_deciles.tsv.gz"))

# 29sp05.2  Assign a per-track sensitivity scale on each held half ----
# For the upper scenario attribute all K36 signal at the high
# reference to a component proportional to that genotype's K27
# profile. The gradient scenario uses only the high-minus-low
# difference. Neither number establishes cross-reactivity.
coefficients <- list()
for (marker in k36) for (half in seq_along(halves)) for (gt in c("ctrl","mut")) {
  names <- profile_ids(marker,gt)
  values <- lab_values(d,marker,gt)
  base <- lab_values(d,"me3",gt)
  h27 <- rowMeans(base[,halves[[half]],drop=FALSE])
  high27 <- mean(h27[high])
  low27 <- mean(h27[low])
  high36 <- colMeans(values[high,,drop=FALSE])
  low36 <- colMeans(values[low,,drop=FALSE])
  stopifnot(high27>low27)
  coefficients[[length(coefficients)+1L]] <- data.table(mark=marker,half=half-1L,track=names,
      gt=gt,n_hi=sum(high),n_lo=sum(low),K27_hi=high27,K27_lo=low27,K36_hi=high36,K36_lo=low36,
      slope=(high36-low36)/(high27-low27),upper=high36/high27)
}
limits <- rbindlist(coefficients)
print(limits[,.(n_tracks=.N,mean_upper=mean(upper),mean_gradient=mean(slope)),by=.(mark,gt)])
write_precise(limits,file.path(out,"specificity_empirical.tsv"))

# 29sp05.3  Prepare the exact active intervals to which the bound will apply ----
# The acquired and RING1B-supported groups use 4,001 bp windows.
# They do not share the rounded 4 kb coordinates above.
active <- group_sites()
print(active[,.N,by=tag])
stopifnot(nrow(active)==4752L,sum(active$tag=="both")==17L,sum(active$tag=="new_only")==37L,
          sum(active$tag=="ring_only")==36L)
saveRDS(active,file.path(out,"active_arms.rds"))
cat("Saved",nrow(limits),"empirical K36 scales and exact active signals in",out,"\n")
