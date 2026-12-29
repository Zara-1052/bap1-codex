# 61_state_mixture/section_61q_heldout_ranges.R
# How much residual normal variation remains after matching on the other atlas series?
# Unit: one weighted group contrast evaluated in a separate atlas sample.
# Inputs: 61i model projections and 61p profile and control matching results.
# Outputs: 61_state_mixture/tables/matched_{range,marker_limits}.tsv and heldout_inputs.rds.
# Working directory: research/R
# Rscript 61_state_mixture/section_61q_heldout_ranges.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/heldout_profiles.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
pd <- reticulate::import("pandas",convert=FALSE)
data.table::setDTthreads(1L)

# 1. Preserve the twelve significant digits read by the downstream analysis,
# alongside the full estimates from 61p. No archived outcome enters this step.
read_matched_input <- function(kind,suffix) {
  name <- paste0("match_",kind,suffix,".tsv.gz")
  d <- read.delim(file.path(out,name))
  path <- file.path(out,paste0("model_",name))
  write_precise(d,path,digits=12L)
  reticulate::py_to_r(pd$read_csv(path,sep="\t",low_memory=FALSE))
}
matched <- list()
for (kind in c("reference","control")) {
  matched[[kind]] <- list(effects=read_matched_input(kind,""),profiles=read_matched_input(kind,"_profiles"),
                          libraries=read_matched_input(kind,"_libraries"))
}
saveRDS(matched,file.path(out,"heldout_inputs.rds"))

# 2. The test series must differ from the selection series. Reconstruct
# paired arithmetic effects as well as the mean-log effect already measured.
ranges <- conditional <- list()
for (data in matched) {
  tested <- subset(data$effects,assay=="end" & train!="both" &
                    (group %in% c("R_gain","R_below","G_both","L_acloss") | comparison!="anchor"))
  for (i in seq_len(nrow(tested))) {
    fit <- tested[i,]
    id <- fit$fit_id
    normal <- subset(data$profiles,fit_id==id & role=="test")
    stopifnot(all(normal$ref==fit$test),fit$test!=fit$train,!anyDuplicated(normal$state))
    normal <- rbind(normal[c("state","a","b")],data.frame(state="uniform",a=1,b=1))
    lab <- subset(data$libraries,fit_id==id & assay=="end")
    values <- as.matrix(lab[match(c("a","b"),lab$side),bulk_names])
    endpoint <- weighted_endpoint(values,fit$bulk_test)
    desc <- data.frame(fit_id=id,group=fit$group,comparison=fit$comparison,train=fit$train,
      normal_test=fit$test,bulk_test=fit$bulk_test,effect=fit$effect,lo=fit$lo,hi=fit$hi,
      arithmetic=endpoint$effect,arithmetic_lo=endpoint$lo,arithmetic_hi=endpoint$hi)

    # 3. First allow any mixture, then restrict the P63 or all-granule
    # contribution. A missing maximum means even zero restriction cannot fit.
    for (key in c("states","fine_bg")) {
      classes <- model_states(key)
      ref <- normal[match(classes,normal$state),]
      a <- ref$a
      b <- ref$b
      for (label in c("P63mat","granule")) {
        member <- as.logical(state_indicator(classes,label))
        point <- abs(fit$effect)
        nearest <- max(0,fit$lo,-fit$hi)
        span <- data.frame(desc,classes=key,required_group=label,needed=point,needed_interval=nearest,
          span_all=vertex_span(a,b,member,0),span_pure=vertex_span(a,b,member,1),
          span_half=vertex_span(a,b,member,.5),span_70=vertex_span(a,b,member,.7),
          max_floor=maximum_floor(a,b,member,point),max_floor_interval=maximum_floor(a,b,member,nearest),
          low_class=classes[which.min(a/b)],high_class=classes[which.max(a/b)])
        if (key=="states" && label=="P63mat") stopifnot(abs(span$span_70-fit$test_max_70)<1e-8)
        if (key=="states" && label=="granule") stopifnot(abs(span$span_pure-fit$test_max_granule)<1e-8)
        ranges[[length(ranges)+1L]] <- span
      }

      # 4. Add information from distant markers without using the tested
      # group contrast to select the feasible mixtures.
      model <- heldout_markers(inputs,fit$train,fit$bulk_test,classes)
      for (pad in c(0,.15)) {
        limits <- conditional_range(model,a,b,pad)
        conditional[[length(conditional)+1L]] <- data.frame(desc,classes=key,slack=pad,limits)
      }
    }
  }
}
ranges <- do.call(rbind,ranges)
print(subset(ranges,classes=="states" & required_group=="granule" & bulk_test=="all" &
  group %in% c("R_gain","G_both","L_acloss") & comparison!="anchor",
  select=c(group,train,effect,lo,hi,span_pure,span_all)))
write_precise(ranges,file.path(out,"matched_range.tsv"))
write_precise(do.call(rbind,conditional),file.path(out,"matched_marker_limits.tsv"))
cat(nrow(ranges),"held-out ranges saved to",out,"\n")
