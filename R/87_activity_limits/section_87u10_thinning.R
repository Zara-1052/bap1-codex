# 87_activity_limits/section_87u10_thinning.R
# Could depth or near-element background create the observed gap?
# Unit: an atlas window × library in one technical thinning or flank subtraction.
# Inputs: 87t02 core and 2–10 kb flank counts and 87t06 fixed archive weights.
# Outputs: tables/flank_subtraction.tsv, thinning.tsv.gz and thinning_hash.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u10_thinning.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
source("87_activity_limits/site_order.R")
panel <- read_profiles()
atlas <- panel$sites$panel=="lineage"
x <- panel$sites[atlas,]
m <- panel$libraries
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(160031L)
repeats <- 64L
flanks <- thinning <- checks <- list()
for (target in c("Frank","Zhao")) {
  weights <- history_pair(panel$groups,target)[atlas,]
  use <- rowSums(weights)>0
  w <- weights[use,]
  for (stage in ages) {
    ac <- m[m$age==stage & m$mark=="ac",]
    ctrl <- ac$genotype=="ctrl"
    y <- fragments(x,ac)[use,]
    background <- fragments(x,ac,TRUE)[use,]*1001/16000

    # 1. Here the curve operates on nonnegative sites. Truncate
    # negative adjusted counts at zero, retaining their weight.
    # Compare with untruncated aggregate subtraction in 87u05.
    for (fraction in c(0,.25,.5,.75,1)) {
      net <- y-fraction*background
      estimate <- evaluate_sites(pmax(net,0),w,ac,rank=FALSE)
      flanks[[length(flanks)+1L]] <- data.frame(age=stage,target,fraction,estimate,
          clip_ctrl=mean(net[,ctrl]<=0),clip_mut=mean(net[,!ctrl]<=0))
    }

    # 2. Target a common expected library depth, sampling independently
    # within each window. Overlapping windows need not draw the same
    # fragment. These technical repetitions cannot supply a biological SE.
    original <- np$ascontiguousarray(y,dtype="int64")
    for (proportion in c(1,.5,.25)) {
      depth <- proportion*min(ac$total)
      keep <- depth/ac$total
      stopifnot(all(keep>0 & keep<=1))
      for (iteration in seq_len(repeats)-1L) {
        obs <- array_from_file(rng$binomial(original,keep))
        stopifnot(all(obs<=y),all(obs>=0))
        meta <- data.frame(age=stage,target,iteration,depth,proportion)
        index <- length(thinning)+1L
        hash <- digest::digest(writeBin(as.integer(t(obs)),raw(),size=4L,endian="little"),
                               algo="sha256",serialize=FALSE)
        checks[[index]] <- data.frame(meta,hash)
        thinning[[index]] <- data.frame(meta,evaluate_sites(obs,w,ac))
      }
      cat(target,stage,proportion,"of smallest library,",repeats,"draws\n")
    }
  }
}
repeated <- bind_rows(thinning)
summary <- repeated %>% group_by(age,target,proportion) %>%
    summarize(across(c(effect,gap_upper,gap_lower,prob_diff),list(min=min,mean=mean,max=max)),.groups="drop")
print(select(summary,age,target,proportion,gap_upper_min,gap_upper_max))
write_precise(bind_rows(flanks),file.path(limit_tables,"flank_subtraction.tsv"))
write_precise(repeated,file.path(limit_tables,"thinning.tsv.gz"))
write_precise(summary,file.path(limit_tables,"thinning_ranges.tsv"))
write_precise(bind_rows(checks),file.path(limit_tables,"thinning_hash.tsv"))
cat(nrow(repeated),"thinning analyses in",limit_tables,"\n")
