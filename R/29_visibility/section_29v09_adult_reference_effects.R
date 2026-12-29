# 29_visibility/section_29v09_adult_reference_effects.R
# Does the adult H3K27me3 response depend on the alignment reference?
# Unit    a weighted log2 ratio per adult library and a mutant minus control effect
# Inputs  29v07 integer midpoint counts, 29v08 weights and 29s chromosome resampling
# Outputs 29_visibility/tables/ mask_pilot_samples.tsv.gz, mask_adult_samples.tsv.gz and mask_adult_effects.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v09_adult_reference_effects.R

library(data.table)
setDTthreads(1L)
source("29_sides/shared_contrasts.R")
source("29_visibility/fragment_visibility.R")
weights <- fread(file.path(out,"mask_weights.tsv.gz"))
meta <- fread(file.path(out,"mask_adult_metrics.tsv"))
pilot <- meta$run[1L]
setorder(meta,condition,rep)
stopifnot(identical(meta$condition,rep(c("ctrl","mut"),each=4L)),all(meta$rep==rep(1:4,2)))
counted <- lapply(file.path(out,"adult_counts",paste0(meta$run,".rds")),readRDS)
signals <- setNames(lapply(mask_modes,function(rule)
      do.call(cbind,lapply(counted,function(x)x[,rule]))),mask_modes)
scores <- c("hard","full","hard_unique","full_unique")
fields <- c("family","model","area")

# 29v09.1  Follow the primary contrast on the original hard index ----
# Divide each unit by its own eligible width first. Sample depth
# cancels in a within-library ratio. The reported absolute values
# instead use one million filtered spots as their denominator.
primary <- weights[model=="primary_base"]
hard <- signals$hard[primary$row,,drop=FALSE]
density <- 1000*hard/primary$bp
upper <- colSums(density*primary$upper)
lower <- colSums(density*primary$lower)
ratio <- log2(upper/lower)
print(data.table(run=meta$run,condition=meta$condition,upper,lower,log2_ratio=ratio))
print(library_effect(ratio))

# 29v09.2  Decompose recovery and compare duplicate policies ----
# Each newly visible midpoint may come from a spot absent on
# the hard reference or from one moving into this window. Compute
# a ratio only for complete and exact-end-collapsed profiles.
region_scores <- function(d) {
  arms <- as.matrix(d[,.(upper,lower)])
  resample <- resample_sides(d$chrom)
  mass <- resample(arms)
  stopifnot(min(mass)>0)
  values <- rows <- counts <- list()
  for (mode in mask_modes) {
    bp <- signals[[mode]][d$row,,drop=FALSE]/d$bp
    counts[[mode]] <- crossprod(arms,bp)*1000
    h <- counts[[mode]][1,]
    l <- counts[[mode]][2,]
    ratio <- rep(NA_real_,nrow(meta))
    if (mode %in% scores) {
      obs <- between_contrast(1000*bp,arms,resample,measure="ratio")
      stopifnot(all(is.finite(obs$sampled)),min(h,l)>0,max(abs(obs$point-log2(h/l)))<1e-10)
      ratio <- obs$point
      values[[mode]] <- obs[c("point","sampled")]
    }
    rows[[mode]] <- cbind(d[1L,..fields],method=mode,
        meta[,.(run,stage,condition,rep,total)],passed=meta[[mode]],
        high_per_kb=h,low_per_kb=l,high_per_million_spots=1e6*h/meta$total,
        low_per_million_spots=1e6*l/meta$total,ratio=ratio)
  }
  stopifnot(max(abs(counts$hard-counts$lost-counts$same_coordinates-counts$changed_hard))<1e-10,
            max(abs(counts$full-counts$gained-counts$same_coordinates-counts$changed_full))<1e-10)
  list(samples=rbindlist(rows),signals=values)
}
groups <- split(weights,by=fields,sorted=TRUE)
analyses <- lapply(groups,region_scores)
samples <- rbindlist(lapply(analyses,"[[","samples"))
stopifnot(max(abs(samples[model=="primary_base" & method=="hard",ratio]-ratio))<1e-10)
write_precise(samples[run==pilot],file.path(out,"mask_pilot_samples.tsv.gz"))
write_precise(samples,file.path(out,"mask_adult_samples.tsv.gz"))

# 29v09.3  Subtract matched measurements before testing ----
# Keep the same chromosome sample on both sides of each difference.
# The library interval is paired by replicate number. Cross-group
# limits report all possible individual contrasts without pairing.
subtract <- function(a,b) list(point=a$point-b$point,sampled=a$sampled-b$sampled)
assess <- function(key,values) {
  values$full_minus_hard <- subtract(values$full,values$hard)
  values$full_unique_minus_hard_unique <- subtract(values$full_unique,values$hard_unique)
  rbindlist(lapply(names(values),function(method) {
    x <- values[[method]]
    effect <- library_effect(x$point,x$sampled)
    cbind(key,method=method,effect[,.(adult=estimate,adult_low=low,adult_high=high,
          adult_chr_low=chr_low,adult_chr_high=chr_high,adult_min_cross=min_cross,adult_max_cross=max_cross)])
  }))
}
effects <- gene <- list()
for (id in names(groups)) {
  key <- groups[[id]][1L,..fields]
  z <- analyses[[id]]$signals
  effects[[id]] <- assess(key,z)
  if (key$family=="gene") gene[[key$area]] <- z
}
for (area in c("tss","interior")) {
  key <- data.table(family="gene",model="projection",area=paste0("local_minus_",area))
  diff <- Map(subtract,gene$local,gene[[area]])
  effects[[key$area]] <- assess(key,diff)
}
results <- rbindlist(effects)
print(results[model %in% c("primary_base","complete","acquired") &
       method %in% c("hard","full","full_minus_hard"),.(model,area,method,adult,adult_low,adult_high)])
write_precise(results,file.path(out,"mask_adult_effects.tsv"))
cat("Saved",nrow(samples),"library measurements and",nrow(results),"adult contrasts in",out,"\n")
