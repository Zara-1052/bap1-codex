# 27_esc/section_27k_h3k27me3_response.R
# Does higher H3K36me2 response accompany lower H3K27me3 response in ESCs?
# Unit: a difference between mutant and control log2 high/low mean
# fragment ratios. Windows can carry weights in both arms after pooling.
# Inputs: 27i count matrices and 27j high and low H3K36me2 group weights.
# Outputs: tables/effects/ weighted library means, all three effect scales,
# chromosome omissions, intervals and unsupported comparisons.
# Optional results after 27x1 go to tables/thirteen with BAP1_CONWAY_COVERAGE=13.
# Working directory: research/R
# Rscript 27_esc/section_27k_h3k27me3_response.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("29_polycomb/overlap_weights.R")
source("27_esc/esc_effects.R")
# The reported series used 14 profiles. The 27x1 contingency has
# 13 measured profiles, of which 12 belong to complete pairs.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
metadata <- file.path(root, "calibration/ev_metadata.rds")
out <- file.path(root,"effects")
dir.create(out,showWarnings=FALSE)
plans <- data.table(width=c(50L,25L,100L,50L),mode=c("all","all","all","distinct"))
primary <- esc_panel(metadata=metadata)
models <- readRDS(file.path(root,"selection/conway_ev_50_all_averages.rds"))

# 27k.1  Follow one pair from raw counts to its ratio of ratios ----
# Within one library, multiplicative normalization cancels between the
# two arms. Use actual counts without adding a pseudocount to this ratio.
w <- models[["active_upper local"]]$weights
pair <- paired_rows(primary,"EV","tri")[1L]
ctrl <- primary$counts[,pair$first]
ko <- primary$counts[,pair$second]
control_ratio <- sum(ctrl*w[,"high"])/sum(ctrl*w[,"low"])
mutant_ratio <- sum(ko*w[,"high"])/sum(ko*w[,"low"])
first_effect <- log2(mutant_ratio)-log2(control_ratio)
cat("EV H3K27me3 pair 1",first_effect,"log2 difference in weighted high/low ratio\n")
first <- primary$sites[,.(row,chrom,start,end)]
first[,`:=`(control=ctrl,mutant=ko,high=w[,"high"],low=w[,"low"])]
write_precise(first,file.path(out,"first_comparison.tsv.gz"))

# 27k.2  Keep assignments fixed when omitting a chromosome ----
# Contrast all three scales on the same observations. A mean of local
# logged CPM differences and a difference in calibrated levels can answer
# different questions from the ratio of weighted means.
for (i in seq_len(nrow(plans))) {
  width <- plans$width[i]
  mode <- plans$mode[i]
  prefix <- paste0("conway_ev_",width,"_",mode,"_")
  fits <- readRDS(file.path(root,"selection",paste0(prefix,"averages.rds")))
  panel <- if(i==1L) primary else esc_panel(width,mode,metadata=metadata)
  results <- unsupported <- list()
  for (name in names(fits)) {
    info <- fits[[name]]
    contrast <- tryCatch(compare_arms(panel,info$weights,rep(TRUE,nrow(panel$sites)),info$key),
                         BalanceFailure=function(e)e)
    if (inherits(contrast,"BalanceFailure")) {
      unsupported[[name]] <- cbind(info$key,split=0L,reason=conditionMessage(contrast))
    } else results[[name]] <- contrast
  }
  effect <- rbindlist(lapply(results,"[[","effects"))
  library_means <- rbindlist(lapply(results,"[[","samples"))
  omissions <- rbindlist(lapply(results,"[[","omissions"))
  failures <- fread(file.path(root,"selection",paste0(prefix,"unsupported.tsv")))
  if (length(unsupported)) failures <- rbindlist(c(list(failures),unsupported),use.names=TRUE,fill=TRUE)
  if (i==1L) stopifnot(abs(first_effect-effect[selection=="active_upper" & model=="local" &
            mark=="tri" & summary=="ratio" & contrast=="EV_1",estimate])<1e-12)
  print(effect[mark=="tri" & summary=="ratio" & contrast=="EV",
       .(width,mode,selection,model,n_site,n_upper,n_lower,estimate,chr_low,chr_high)])
  write_precise(effect,file.path(out,paste0(prefix,"effects.tsv.gz")))
  write_precise(library_means,file.path(out,paste0(prefix,"samples.tsv.gz")))
  write_precise(omissions,file.path(out,paste0(prefix,"omissions.tsv.gz")))
  write_precise(failures,file.path(out,paste0(prefix,"unsupported.tsv")))
}
cat("Saved paired responses and chromosome omissions in",out,"\n")
