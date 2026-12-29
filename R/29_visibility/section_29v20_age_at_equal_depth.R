# 29_visibility/section_29v20_age_at_equal_depth.R
# At a common read depth, is the high-side H3K27me3 deficit still more pronounced in adults?
# Unit    one score per library under each reference, scale and trial, with one observation per library in inference
# Inputs  29v12 paired subsamples, 29v16–17 fixed weights and 29v09 adult contrast check
# Outputs 29_visibility/tables/ mask_subset_effects.tsv and mask_subset_samples.tsv.gz
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v20_age_at_equal_depth.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_age.R")
meta <- fread(file.path(out,"subset_records.tsv"))
observed <- fread(file.path(out,"mask_subset_counts.tsv.gz"))
thin <- readRDS(file.path(out,"subset_draws.rds"))
adult <- fread(file.path(out,"mask_adult_effects.tsv"))
weights <- rbind(fread(file.path(out,"k36_metrics_center_weights.tsv.gz")),
                 fread(file.path(out,"k36_metrics_flanks_weights.tsv.gz")),fill=TRUE)
weights <- weights[population=="all" & driver==baseline & driver %in% c("usual","rank")]
stopifnot(nrow(meta)==12L,all(meta$condition==c("ctrl","ctrl","mut","mut",rep(c("ctrl","mut"),each=4L))))

# 29v20.1  Inspect the 20 equal-depth values of one library ----
# The trial target is 722,391 eligible autosomal midpoints per
# mapping. See 29v12 to change that target for all profiles.
centers <- which(observed$panel=="summit")
primary <- weights[region=="center" & driver=="usual"]
stopifnot(identical(primary$landmark,observed$key[centers]))
first <- thin$full[centers,1,]
example <- log2(colSums(first*primary$upper)/colSums(first*primary$lower))
print(data.table(run=meta$key[1L],trial=seq_along(example)-1L,log2_ratio=example))
cat("Library mean",mean(example),"technical range",range(example),"\n")

# 29v20.2  Use identical positions across references and depth draws ----
# A center uses one region. A flank comparison stacks left
# and right in matching order. Verify unthinned scores using
# the trial formula as well.
rows <- list()
for (band in c("center","inner","near","outer")) {
  sides <- if (band=="center") "summit" else c("left","right")
  indices <- setNames(lapply(sides,function(side)which(observed$panel==side & observed$region==band)),sides)
  locations <- observed[indices[[1L]]]
  draws <- chromosome_draws(locations$chrom)
  recorded <- thinned <- list()
  for (ref in mask_labels) {
    fields <- paste0(meta$key,"_",ref)
    raw <- lapply(indices,function(i)as.matrix(observed[i,..fields]))
    sampled <- lapply(indices,function(i)thin[[ref]][i,,,drop=FALSE])
    once <- lapply(raw,function(m)array(m,c(dim(m),1L)))
    for (driver_name in c("usual","rank")) {
      m <- weights[region==band & driver==driver_name]
      m <- m[match(locations$key,landmark)]
      for (i in indices) stopifnot(identical(m$landmark,observed$key[i]))
      w <- if (band=="center") as.matrix(m[,.(upper,lower)]) else as.matrix(m[,.(left,right)])
      baseline <- measured_response(raw,w,locations$chrom,draws)
      check <- trial_response(once,w)
      for (measure in names(check)) stopifnot(max(abs(check[[measure]]$value[,1L]-baseline[[measure]]$value))<1e-9)
      recorded[[ref]][[driver_name]] <- baseline
      thinned[[ref]][[driver_name]] <- trial_response(sampled,w)
    }
  }

  # 29v20.3  Fit changes of reference, ranking or depth within libraries ----
  # Each age uses its own collection design. The P12 panel
  # includes only the four females from the first collection.
  # Sex and collection differ across ages, limiting interpretation.
  for (metric in names(thinned$hard$usual)) {
    changes <- depth_changes(recorded,thinned,metric)
    for (depth in names(changes)) for (ref in names(changes[[depth]])) {
      by_scale <- changes[[depth]][[ref]]
      for (driver in names(by_scale)) {
        key <- data.table(region=band,measurement=metric,reference=ref,driver=driver,depth=depth)
        rows[[length(rows)+1L]] <- depth_summary(by_scale[[driver]],meta,key)
      }
    }
  }
  cat(band,"assessed on both references\n")
}
results <- rbindlist(lapply(rows,"[[","effects"),fill=TRUE)
samples <- rbindlist(lapply(rows,"[[","samples"))
for (band in c("center","inner","near","outer")) for (ref in mask_labels) {
  policy <- if (band=="center") "primary_base" else "complete"
  prior <- adult[area==band & model==policy & method==ref,adult]
  reproduced <- results[region==band & reference==ref & driver=="usual" & measurement=="ratio" &
                        age=="adult" & depth=="recorded",estimate]
  stopifnot(length(prior)==1L,length(reproduced)==1L,abs(prior-reproduced)<1e-9)
}
print(results[age=="adult_minus_early" & driver=="usual" & measurement=="ratio" & reference=="full",
              .(region,depth,estimate,low,high,trial_min,trial_max)])
write_precise(results,file.path(out,"mask_subset_effects.tsv"))
write_precise(samples,file.path(out,"mask_subset_samples.tsv.gz"))
cat("Saved",nrow(results),"effects and",nrow(samples),"individual scores in",out,"\n")
