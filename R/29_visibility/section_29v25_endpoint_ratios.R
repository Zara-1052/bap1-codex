# 29_visibility/section_29v25_endpoint_ratios.R
# How far below the reference boundary do sites remain when the full index is used?
# Unit    one measurement per original library and active window, then one mean per animal
# Inputs  29v24 three count matrices, 29r11 reference flags and 29r14 calibration choices
# Outputs 29_visibility/tables/ endpoint_mask calibration, groups, samples and site estimates
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v25_endpoint_ratios.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_visibility/tables"
raw <- "29_raw/tables/precision"
meta <- fread(file.path(out,"endpoint_profiles.tsv"))
counts <- fread(file.path(out,"endpoint_mask_counts.tsv.gz"))
sites <- fread(file.path(out,"endpoint_labels.tsv.gz"))
refs <- fread(file.path(raw,"raw_adult_reference_map30.tsv.gz"))[held==FALSE]
thresholds <- fread(file.path(raw,"raw_adult_thresholds.tsv"))
controls <- meta$condition=="ctrl"
modes <- c("original","hard","full")
benchmark <- .10
index <- seq_len(nrow(sites))
reference_rows <- nrow(sites)+seq_len(nrow(refs))
stopifnot(identical(sites$landmark,counts$landmark[index]),
          identical(refs$landmark,counts$landmark[reference_rows]))

# 29v25.1  Reproduce the original adult calibration on counts ----
# Divide by each library's median over the calibration windows.
# The control mean at the tenth percentile is the reference
# boundary. Re-estimate both parts under each pairing strategy.
channels <- paste0("original_",meta$run)
y <- as.matrix(counts[,..channels])
middle <- apply(y[reference_rows,],2L,median)
relative <- sweep(y,2L,middle,"/")
cut <- as.numeric(quantile(rowMeans(relative[reference_rows,controls]),benchmark))
expected <- thresholds[mode=="map30" & reference=="primary" & quantile==benchmark,cutoff]
stopifnot(length(expected)==1L,abs(cut-expected)<1e-12)
print(data.table(run=meta$run,median=middle,benchmark=cut,expected=cut*middle))

# 29v25.2  Preserve every site and its original count-model decisions ----
# The smaller paired mappings provide a signal comparison only.
# A value below 1 does not imply a new site-level significance call.
groups <- list(all=rep(TRUE,nrow(sites)),low_gains=sites$gain_below,
          other_genes=sites$gene_panel & !sites$three_mark,three_mark=sites$three_mark,
          new_peaks=sites$new_site)
references <- list(primary=rep(TRUE,nrow(refs)),disjoint=!refs$near_active)
calibration <- scores <- summaries <- list()
interval <- function(x) {
  stopifnot(length(x)==4L,all(is.finite(x)))
  width <- qt(.975,3L)*sd(x)/2
  data.table(mean=mean(x),low=mean(x)-width,high=mean(x)+width)
}
for (name in names(references)) {
  anchor <- reference_rows[references[[name]]]
  profiles <- list()
  for (mode in modes) {
    columns <- paste(mode,meta$run,sep="_")
    values <- as.matrix(counts[,..columns])
    med <- apply(values[anchor,],2L,median)
    stopifnot(min(med)>0)
    normalized <- sweep(values,2L,med,"/")
    bound <- as.numeric(quantile(rowMeans(normalized[anchor,controls]),benchmark))
    slice <- normalized[index,]/bound
    profiles[[mode]] <- slice
    calibration[[paste(name,mode)]] <- cbind(reference=name,profile=mode,meta[,.(run,condition,rep)],
             reference_n=length(anchor),median=med,benchmark=bound,expected=bound*med)
    if (name=="primary") {
      sites[,(paste0(mode,"_ctrl")):=rowMeans(slice[,controls])]
      sites[,(paste0(mode,"_mut")):=rowMeans(slice[,!controls])]
    }
  }

  # 29v25.3  Distinguish a low average from four low measurements ----
  # Sites receive equal weight within a group. The uncertainty
  # uses the four library means and their matched differences.
  for (group in names(groups)) for (genotype in c("ctrl","mut")) {
    use <- groups[[group]]
    sample <- which(meta$condition==genotype)
    means <- list()
    for (mode in modes) {
      score <- profiles[[mode]][use,sample,drop=FALSE]
      individual <- rowMeans(score)
      per_sample <- colMeans(score)
      means[[mode]] <- per_sample
      key <- data.table(reference=name,profile=mode,group=group,condition=genotype)
      scores[[length(scores)+1L]] <- cbind(key,run=meta$run[sample],score=per_sample)
      summaries[[length(summaries)+1L]] <- cbind(key,measure="fraction_of_boundary",n=sum(use),
          below=sum(individual<1),below_in_all_four=sum(rowSums(score>=1)==0L),zero=sum(individual==0),
          median=median(individual),maximum=max(individual),interval(per_sample))
    }
    change <- means$full-means$hard
    summaries[[length(summaries)+1L]] <- cbind(
        data.table(reference=name,profile="full_minus_hard",group=group,condition=genotype,
              measure="paired_difference",n=sum(use)),interval(change))
  }
}
summary <- rbindlist(summaries,fill=TRUE)
print(summary[reference=="primary" & condition=="mut" & group %in% c("low_gains","three_mark"),
     .(profile,group,n,below,below_in_all_four,mean,low,high)])
lost <- sites[gain_below==TRUE & full_mut>=1]
print(lost[,.(landmark,original_mut,hard_mut,full_mut)])
write_precise(lost,file.path(out,"endpoint_crossings.tsv"))
write_precise(rbindlist(calibration),file.path(out,"endpoint_mask_calibration.tsv"))
write_precise(rbindlist(scores),file.path(out,"endpoint_mask_samples.tsv"))
write_precise(summary,file.path(out,"endpoint_mask_groups.tsv"))
write_precise(sites,file.path(out,"endpoint_mask_sites.tsv.gz"))
cat("Saved",nrow(sites),"endpoint records and",nrow(summary),"pooled comparisons in",out,"\n")
