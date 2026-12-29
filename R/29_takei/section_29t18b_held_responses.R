# 29_takei/section_29t18b_held_responses.R
# Do peaks and fragment contrasts recur when the assigning image mouse changes?
# Unit    One site per 200 kb bin and its matched responses in each age and genotype.
# Inputs  29t14a independent H3K27me3 measurements and 29t18a conditional assignments.
# Outputs 29_takei/tables/transfer/ takei_{stratified,allspots} rates,
#         effects and library-level values with explicit inclusion flags.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t18b_held_responses.R

library(data.table)
setDTthreads(1L)
source("29_takei/conditional_profiles.R")
out <- transfer
sites <- image_sites("median","single")
policies <- c("ratio","difference","meanlog")

# 29t18b.1  Compare three numerical definitions of acquisition ----
# Counts of events use the actual assigned samples. Frequencies use
# the current arm weights. A weighted difference of 0.01 is one
# percentage point. The resamples use whole chromosomes.
weighted_events <- function(d,high,w,boot) {
  records <- lapply(events,function(name) {
    y <- as.numeric(d[[name]])
    response <- between_contrast(matrix(y,ncol=1L),w,boot,"difference")
    limits <- quantile(response$sampled,c(.025,.975),type=7,names=FALSE)
    data.table(endpoint=name,n_case=sum(high),n_alt=sum(!high),events_case=sum(y[high]),
        events_alt=sum(y[!high]),high=response$upper,low=response$lower,
        difference=response$point,chr_low=limits[1L],chr_high=limits[2L])
  })
  rbindlist(records)
}

# 29t18b.2  Evaluate H3K27me3 in the libraries left out of the match ----
# The conditional match uses no adult me3 control, allowing all four
# adult pairs. Matching on controls A leaves B for evaluation and vice
# versa. Every early pair remains available. Only meanlog adds 0.25 CPM.
for (population in names(population_names)) {
  prefix <- file.path(out,paste0("takei_",population_names[[population]],"_"))
  support <- fread(paste0(prefix,"support.tsv"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"))
  assignments <- fread(paste0(prefix,"assignments.tsv.gz"))
  estimates <- samples <- frequencies <- list()
  for (j in seq_len(nrow(support))) {
    key <- support[j,..conditional_keys]
    enrollment <- assignments[selection==key$selection & assign_rep==key$assign_rep & keep==TRUE]
    chosen <- weights[key,on=conditional_keys]
    d <- sites[match(chosen$landmark,landmark)]
    stopifnot(identical(chosen$landmark,enrollment$landmark),identical(d$bin_id,chosen$bin_id))
    w <- as.matrix(chosen[,.(upper,lower)])
    boot <- resample_sides(d$chrom)
    event <- weighted_events(d,enrollment$upper,w,boot)
    frequencies[[j]] <- cbind(key,event)
    y <- site_counts(d)
    for (method in policies) {
      result <- site_response(y,w,d$chrom,method,key$rule,boot)
      stamp <- cbind(key,mode=method)
      estimates[[length(estimates)+1L]] <- cbind(stamp,result$effects)
      samples[[length(samples)+1L]] <- cbind(stamp,result$samples)
    }
  }
  effects <- rbindlist(estimates)
  print(effects[selection=="without_K27me3" & rule=="conditional",
        .(assign_rep,mode,early,adult,adult_low,adult_high,adult_chr_low,adult_chr_high)])
  print(rbindlist(frequencies)[selection=="without_K27me3" & rule=="conditional" & endpoint=="relative_new"])
  write_precise(effects,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(frequencies),paste0(prefix,"rates.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"libraries.tsv.gz"))
  cat("Saved",nrow(effects),"sample and chromosome comparisons for",population,"spots in",out,"\n")
}
