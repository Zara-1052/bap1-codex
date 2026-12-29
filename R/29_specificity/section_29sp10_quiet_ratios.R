# 29_specificity/section_29sp10_quiet_ratios.R
# Does each assay favor the quiet windows over transcribed 3′ gene segments?
# Unit    one library-specific ratio of mean signal against the same expressed reference
# Inputs  29sp09 measurement panels, selected groups and public-to-laboratory key
# Outputs 29_specificity/tables/ laas P21, both and all ratios, libraries, input-relative quantities and chromosome draws
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp10_quiet_ratios.R

library(data.table)
setDTthreads(1L)
source("29_specificity/normal_profiles.R")
out <- specific_root
d <- readRDS(file.path(out,"normal_classes.rds"))
signals <- readRDS(file.path(out,"assay_values.rds"))
sources <- fread(file.path(out,"assay_groups.tsv"))
groups <- d$groups
chromosome <- as.integer(sub("^chr","",d$locations$chrom))
seed <- 971305L
repeats <- 5000L

# 29sp10.1  Take ratios within library before averaging the profiles ----
# An IP run and its input do not establish independent biological
# replication. Preserve their library-level ratios separately.
baseline <- groups$expressed_3
q <- groups$both_upper_quartile
example <- signals$ctrl_H3K36me3_CUT
print(colMeans(example[q,])/colMeans(example[baseline,]))
stopifnot(setequal(chromosome,1:19),sum(baseline)==124L)

# 29sp10.2  Resample chromosome numbers in numeric order ----
# Preserve each sampled chromosome's numerator, denominator
# and reference-set covariance. Omit draws without any eligible
# position in either arm, then normalize by the sampled counts.
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(seed)
draws <- reticulate::py_to_r(rng$multinomial(19L,rep(1/19,19L),size=repeats))
colnames(draws) <- autos
saveRDS(draws,file.path(out,"normal_chromosomes.rds"))
contribution <- function(values,selected) {
  counts <- tabulate(chromosome[selected],nbins=19L)
  sums <- matrix(0,19L,ncol(values))
  total <- rowsum(values[selected,,drop=FALSE],chromosome[selected],reorder=TRUE)
  sums[as.integer(rownames(total)),] <- total
  list(n=counts,sum=sums,raw=colSums(sums)/sum(counts))
}
ratios <- individual <- resampled <- list()
for (field in names(signals)) {
  y <- signals[[field]]
  key <- sources[label==field,.(cohort,mark,assay)][1L]
  ref <- contribution(y,baseline)
  stopifnot(min(ref$raw)>0)
  for (group in names(groups)) {
    x <- contribution(y,groups[[group]])
    direct <- x$raw/ref$raw
    k <- length(direct)
    width <- if (k>1L) qt(.975,k-1L)*sd(direct)/sqrt(k) else NA_real_
    use <- as.vector((draws%*%x$n)>0 & (draws%*%ref$n)>0)
    w <- draws[use,,drop=FALSE]
    signal <- (w%*%x$sum)/as.vector(w%*%x$n)
    normal <- (w%*%ref$sum)/as.vector(w%*%ref$n)
    boot <- rowMeans(signal/normal)
    stopifnot(all(is.finite(boot)))
    limits <- quantile(boot,c(.025,.975),names=FALSE)
    resampled[[field]][[group]] <- list(point=mean(direct),draw=boot,used=use)
    stamp <- cbind(key,group=group)
    id <- paste(field,group)
    ratios[[id]] <- cbind(stamp,n=sum(x$n),n_chr=sum(x$n>0),n_ref=sum(ref$n),n_libraries=k,
      group_mean=mean(x$raw),ref_mean=mean(ref$raw),ratio=mean(direct),min=min(direct),max=max(direct),
      sample_low=mean(direct)-width,sample_high=mean(direct)+width,chrom_low=limits[1],chrom_high=limits[2])
    individual[[id]] <- cbind(stamp,index=seq_len(k),n=sum(x$n),group_mean=x$raw,ref_mean=ref$raw,ratio=direct)
  }
}

# 29sp10.3  Compare IP and input ratios within the same chromosome draw ----
# A mean of sample ratios is different from a ratio of pooled
# profile means. The normalized quantity divides the former
# by the corresponding input sample statistic.
relative <- list()
for (field in names(signals)[endsWith(names(signals),"_IP")]) {
  input <- sub("_IP$","_input",field)
  key <- sources[label==field,.(cohort,mark)][1L]
  for (group in names(groups)) {
    a <- resampled[[field]][[group]]
    b <- resampled[[input]][[group]]
    stopifnot(identical(a$used,b$used))
    bounds <- quantile(a$draw/b$draw,c(.025,.975))
    relative[[paste(field,group)]] <- cbind(key,group=group,IP=a$point,input=b$point,
                    relative=a$point/b$point,chrom_low=bounds[1],chrom_high=bounds[2])
  }
}
all <- rbindlist(ratios)
libraries <- rbindlist(individual)
adjusted <- rbindlist(relative)
print(all[mark=="H3K36me3" & group=="both_upper_quartile",
         .(cohort,assay,n,n_ref,n_libraries,ratio,chrom_low,chrom_high)])
for (release in releases) {
  keep <- release_ids(sources,release)
  use <- unique(keep[,.(cohort,mark,assay)])
  ip <- use[assay=="IP",.(cohort,mark)]
  prefix <- file.path(out,paste0("laas_",release,"_"))
  write_precise(all[use,on=c("cohort","mark","assay")],paste0(prefix,"ratios.tsv.gz"))
  write_precise(libraries[use,on=c("cohort","mark","assay")],paste0(prefix,"libraries.tsv.gz"))
  write_precise(adjusted[ip,on=c("cohort","mark")],paste0(prefix,"control.tsv.gz"))
}
cat("Saved",nrow(all),"group and",nrow(libraries),"library ratios in",out,"\n")
