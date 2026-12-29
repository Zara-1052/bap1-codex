# 29_contacts/zic_estimates.R
# Shared interval and two-site effects. Batch intercepts precede the
# genotype coefficient. All contrasts are mutant minus control.
source("29_contacts/zic_regions.R")
source("29_polycomb/landmark_signals.R")
source("shared/decimal_input.R")
primary <- histone_key[role=="primary"]
pools <- fread("01_measurements/tables/evoc_samples.tsv",select=c("sample_id","stage","condition","sex"))
pools[,condition:=ifelse(condition=="control","ctrl","mut")]
pools[,block:=sex]
pools[stage=="adult",block:=paste(sex,ifelse(endsWith(sample_id,"-B2"),"True","False"),sep="_")]
np <- reticulate::import("numpy",convert=FALSE)
python <- reticulate::import_builtins(convert=FALSE)

# Evaluate the two balanced-group estimates. A multistratum fit
# also applies to the paired regional scores within each library.
# For a single stratum use independent variances and Welch degrees
# of freedom. Single precision only applies at the original summit
# panel boundary and its unpaired summary operations.
group_change <- function(y,condition,block,single=FALSE) {
  stopifnot(all(is.finite(y)),length(y)==length(condition),length(block)==length(y))
  mutant <- condition=="mut"
  ctrl <- y[!mutant]
  mut <- y[mutant]
  sizes <- c(length(ctrl),length(mut))
  stopifnot(min(sizes)>=2L)
  if (single) {
    # NumPy uses pairwise summation for longer contiguous vectors.
    mean_sd <- function(values) {
      x <- np$asarray(values,dtype="float32")
      c(as.numeric(reticulate::py_to_r(np$mean(x))),as.numeric(reticulate::py_to_r(np$var(x,ddof=1L))))
    }
    c_summary <- mean_sd(ctrl)
    m_summary <- mean_sd(mut)
    ctrl_mean <- c_summary[1]
    mut_mean <- m_summary[1]
    delta <- float32(mut_mean-ctrl_mean)
  } else {
    ctrl_mean <- mean(ctrl)
    mut_mean <- mean(mut)
    delta <- mut_mean-ctrl_mean
  }
  estimand <- delta
  if (length(unique(block))>1L) {
    design <- model.matrix(~0+factor(block)+mutant)
    design[,ncol(design)] <- as.integer(mutant)
    fit <- lm(y~0+design)
    stopifnot(fit$rank==ncol(design))
    estimand <- unname(tail(coef(fit),1))
    se <- sqrt(tail(diag(vcov(fit)),1))
    df <- df.residual(fit)
  } else if (single) {
    v <- float32(c(c_summary[2],m_summary[2])/sizes)
    total <- float32(sum(v))
    se <- float32(sqrt(total))
    denominator <- float32(sum(float32(float32(v^2)/(sizes-1))))
    # The original numerator was a NumPy float32 scalar power.
    # At two sites this rounds one unit higher than multiplication
    # in float32. The denominator uses the array square above.
    square <- as.numeric(reticulate::py_to_r(python$pow(np$float32(total),2L)))
    df <- if (total>0L) float32(square/denominator) else NA_real_
  } else {
    v <- c(var(ctrl),var(mut))/sizes
    se <- sqrt(sum(v))
    df <- if (sum(v)>0L) sum(v)^2/sum(v^2/(sizes-1)) else NA_real_
  }
  half <- qt(.975,df)*se
  pairs <- outer(mut,ctrl,"-")
  list(ctrl=ctrl_mean,mut=mut_mean,unadjusted=delta,effect=estimand,low=unname(estimand-half),
       high=unname(estimand+half),se=unname(se),df=df,lt=sum(pairs<0),gt=sum(pairs>0))
}
# Log2 heights of all individual tracks. Preserve the original
# float32 ufunc for 03b without demoting the 50 bp locus integral.
library_log <- function(values,single=FALSE) {
  if (!single) return(signal_log(values))
  shifted <- np$asfortranarray(values+1,dtype="float32")
  array_from_file(np$log2(shifted))
}
# Samples in a single matrix share one assay, one unit and one age.
# No estimate is made for an interval without any shared CpG.
regional_effects <- function(region,ncg,observations,groups,stage,mark,units,single=FALSE) {
  counts <- table(groups$block,groups$condition)
  stopifnot(all(counts[,"ctrl"]==counts[,"mut"]),ncol(observations)==nrow(groups))
  missing <- rowSums(!is.finite(observations))
  stopifnot(all(missing %in% c(0L,ncol(observations))))
  keep <- which(missing==0L)
  results <- rbindlist(lapply(keep,function(i)
    group_change(observations[i,],groups$condition,groups$block,single)))
  stopifnot(all(abs(results$unadjusted-results$effect)<=2e-6+1e-4*abs(results$effect)))
  data.table(region=region[keep],stage=stage,mark=mark,units=units,n_per_group=nrow(groups)%/%2L,
             strata=nrow(counts),control=results$ctrl,mutant=results$mut,effect=results$unadjusted,
             low=results$low,high=results$high,lt=results$lt,gt=results$gt,ncg=ncg[keep])
}
# Represent one mark independently before collecting the other panels.
mark_effect <- function(data,age,antibody,single=FALSE) {
  libraries <- primary[stage==age & mark==antibody][order(condition,batch,replicate)]
  libraries[,block:=batch]
  signal <- as.matrix(data[,libraries$track,with=FALSE])
  values <- library_log(signal,single)
  regional_effects(data$region,data$ncg,values,libraries,age,antibody,"log2(1+signal)",single)
}
pool_rates <- function(data,roster) {
  mc <- as.matrix(data[,paste0(roster$sample_id,"_mc"),with=FALSE])
  hmc <- as.matrix(data[,paste0(roster$sample_id,"_hmc"),with=FALSE])
  list(mc=mc,hmc=hmc,sum=mc+hmc)
}
assay_effects <- function(data,single=FALSE) {
  assays <- unique(primary[,.(stage,mark)])[order(stage,mark)]
  estimates <- lapply(seq_len(nrow(assays)),function(i) mark_effect(data,assays$stage[i],assays$mark[i],single))
  for (age in c("P12","adult")) {
    libraries <- pools[stage==age]
    fractions <- pool_rates(data,libraries)
    for (mark in names(fractions)) {
      estimates[[length(estimates)+1L]] <- regional_effects(data$region,data$ncg,
             fractions[[mark]],libraries,age,mark,"fraction")
    }
  }
  rbindlist(estimates)
}
