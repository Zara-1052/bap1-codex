# 61_state_mixture/postnatal_states.R
# Add normal postnatal states without changing the original site memberships.

# Granule classes require ten nuclei in total, other classes require ten
# in each sex. Exclude the original class list and the two low-quality labels.
additional_states <- function(samples,states) {
  include <- samples$Dev_stage %in% c("P0","P04","P07","P14") &
    !samples$key_id %in% states$key_id & !samples$Cell_type %in% c("Low_quality","Apoptotic_GCs")
  d <- samples[include,]
  pairs <- unique(d[c("Dev_stage","Cell_type")])
  pairs <- pairs[order(pairs$Dev_stage,pairs$Cell_type,method="radix"),]
  blocks <- lapply(seq_len(nrow(pairs)),function(i) {
    label <- pairs$Cell_type[i]
    age <- pairs$Dev_stage[i]
    b <- d[d$Dev_stage==age & d$Cell_type==label,]
    granule <- grepl("^(GC_|GCP_)",label)
    if (nrow(b)!=2L || !setequal(b$Sex,c("F","M")) || sum(b$n)<10L) return(NULL)
    if (!granule && min(b$n)<10L) return(NULL)
    b$key <- paste(if (granule) "earlier" else "nongranule",age,label,sep="_")
    b$earlier <- granule
    b
  })
  selected <- do.call(rbind,blocks)
  stopifnot(!anyDuplicated(selected$key_id),!any(selected$key_id %in% states$key_id))
  selected
}

extra_signal <- function(sex,extras,counts,elements,panels,selector) {
  keys <- sort(unique(extras$key),method="radix")
  signal <- vapply(keys,function(key) {
    ids <- extras$key_id[extras$key==key & (sex=="both" | extras$Sex==sex)]
    rowSums(counts[elements$order+1L,ids,drop=FALSE])
  },numeric(nrow(elements)))
  raw <- as.matrix(selector%*%signal)
  relative <- panel_scaling(panels,raw)$relative
  data.frame(panel_id=panels$panel_id,relative,ref=sex)
}

# The last sensitivity permits each reference series to contribute
# independently, with the same diffuse uniform component for both.
augment_profiles <- function(inputs,extra,spec,kind) {
  d <- model_panels(inputs,spec)$d
  if (kind %in% c("states","fine_bg")) return(list(d=d,classes=model_states(kind)))
  if (kind=="observed") {
    d$input_control <- d$base
    return(list(d=d,classes=c("input_control",state_names)))
  }
  if (kind %in% c("earlier","postnatal")) {
    profiles <- extra[[spec$reference]]
    labels <- setdiff(names(profiles),c("panel_id","ref"))
    if (kind=="earlier") labels <- labels[startsWith(labels,"earlier_")]
    stopifnot(all(profiles$panel_id[d$panel_id+1L]==d$panel_id))
    d[labels] <- profiles[d$panel_id+1L,labels]
    return(list(d=d,classes=c(model_states("fine_bg"),labels)))
  }
  stopifnot(kind=="each_library")
  labels <- "uniform"
  for (sex in c("F","M")) {
    spec$reference <- sex
    s <- augment_profiles(inputs,extra,spec,"postnatal")
    add <- setdiff(s$classes,"uniform")
    names <- paste0(add,"@",sex)
    d[names] <- s$d[rownames(d),add]
    labels <- c(labels,names)
  }
  list(d=d,classes=labels)
}
joint_settings <- function(arm) {
  models <- list()
  for (kind in c("states","fine_bg","earlier","postnatal","observed","each_library")) {
    choices <- if (kind=="observed") "observed" else c("free","dominant")
    models[[kind]] <- data.frame(specification(train=arm,classes=kind),origin=choices)
  }
  models$sensitivity <- data.frame(rbind(specification(train=arm,split="22"),
    specification(train=arm,mode=c("buffer","wide","partial")),
    specification(train=arm,assay=c("mid","end_dup"))),origin="free")
  do.call(rbind,models)
}
joint_classes <- function(classes) {
  plain <- sub("Q.*","",sub("@.*","",classes))
  list(earlier=as.numeric(plain %in% early_states | startsWith(plain,"earlier_")),
       mature=as.numeric(plain=="P63mat"))
}
joint_constraints <- function(model,origin,groups) {
  if (origin=="free") return(model$restrictions)
  if (origin=="observed") {
    i <- model$classes=="input_control"
    stopifnot(sum(i)==1L)
    return(rbind(model$control-c(as.numeric(i),model$zero)))
  }
  stopifnot(origin=="dominant")
  rbind(.7*model$control-c(groups$mature,model$zero),
        c(groups$earlier,model$zero)-.02*model$control)
}

# Which row is most limiting? Several inequalities bind at once. Preserve
# the binary64 normalization and matrix product before choosing the first maximum.
active_marker <- function(model,solution) {
  x <- solution$weights
  i <- seq_along(model$classes)
  scale <- reticulate::py_to_r(np_lp$sum(array(x[i])))
  predicted <- function(indices) array_from_file(np_lp$matmul(model$profile,array(x[indices]/scale)))
  response <- array_from_file(np_lp$log2(array(predicted(-i)/predicted(i))))
  stopifnot(max(abs(solution$predicted-response))<1e-10)
  residual <- response-model$effect
  j <- which.max(abs(residual)-model$width)
  data.frame(largest=rownames(model$profile)[j],active_difference=residual[j],allowance=model$width[j])
}

# A feasible joint fit does not fix the mature granule contribution.
# Bound it separately in the two genotypes under the given log2 padding.
mature_maxima <- function(model,mature,pad) {
  A <- coefficients_at(model,pad)
  ctrl <- c(mature,model$zero)
  mut <- c(model$zero,mature)
  x <- solve_linear(A,ctrl,model$control)
  y <- solve_linear(A,mut,model$mutant)
  check_mixture(model,x,pad)
  check_mixture(model,y,pad)
  c(ctrl=sum(ctrl*x),mut=sum(mut*y))
}
