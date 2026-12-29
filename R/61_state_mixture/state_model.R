# 61_state_mixture/state_model.R
# The mixture scale is a fraction of distant ATAC insertions. It is not a
# cell fraction. Group labels refer to the 61d normal atlas and site panels.
primary_targets <- c("R_gain","R_below","G_both","G_neither","L_acloss","L_rest","G_all","L_all")
other_targets <- c("GD_both","GD_neither","LD_acloss","LD_rest","RD_gain","RD_below","L_both")
primary_pairs <- target_pairs[c(1,3,5,7,8)]
quantitative_pairs <- lapply(state_pairs,function(pair)
  paste0("pair/",c(paste(pair,collapse="_vs_"),paste(rev(pair),collapse="_vs_"))))
held_out <- c(F="M",M="F",both="both")
marker_families <- list(all=c("specific","bright","pair","similar"),distal="distal",
  specific="specific",bright="bright",pair="pair",no_similar=c("specific","bright","pair"),
  published="published")
fine_base <- c("P14diff","P14mat","P63mat")
model_states <- function(set) {
  fine_names <- paste0(rep(fine_base,each=4L),"Q",1:4)
  fine <- c(setdiff(state_names,fine_base),fine_names)
  switch(set,states=state_names,states_bg=c(state_names,"uniform"),fine=fine,
    fine_bg=c(fine,"uniform"),mature=c("P63mat",other_states),granule=granule_states,
    no_rare=setdiff(state_names,c("IntEarly","Purkinje")),stop("Unknown model ",set))
}
state_indicator <- function(classes,key) {
  member <- switch(key,earlier=early_states,P14=c("P14diff","P14mat"),early=early_states[1:6],
                   other=other_states,granule=granule_states,key)
  as.numeric(sub("Q.*","",classes) %in% member)
}
state_totals <- function(weights,classes) {
  groups <- c("P63mat","P14mat","P14diff","earlier","early","other","uniform")
  vapply(groups,function(key) sum(state_indicator(classes,key)*weights)/sum(weights),0)
}

# Vary one assumption at a time in a single, inspectable row.
specification <- function(train="F",reference=unname(held_out[train]),mode="main",assay="end",
                          split="11",classes="states",markers="all") {
  data.frame(mode=mode,assay=assay,split=split,train=train,reference=reference,classes=classes,
             markers=markers,stringsAsFactors=FALSE)
}

# The arithmetic-mean mixture prediction differs from the average log2
# ratio in 61e. Linearize around each genotype mean to retain the within-
# preparation covariance when two panel measurements enter a contrast.
linearized <- function(v) {
  # Match the six binary64 additions made in library order. Extended
  # precision would change which one of several active LP rows is printed.
  control <- Reduce("+",as.data.frame(v[,!mutant,drop=FALSE]))/sum(!mutant)
  case <- Reduce("+",as.data.frame(v[,mutant,drop=FALSE]))/sum(mutant)
  means <- cbind(control,case)[,1L+mutant]
  stopifnot(all(means>0))
  np <- reticulate::import("numpy",convert=FALSE)
  reticulate::py_to_r(np$log2(means))+(v/means-1)/log(2)
}
constraint_effect <- function(z) {
  q <- library_effect(z,exact=FALSE)
  # Re-evaluate the same 12-column OLS contrast in the original
  # row-major BLAS order for the constraints. Keep a direct check against
  # the R coefficient and standard error for each included marker.
  np <- reticulate::import("numpy",convert=FALSE)
  effect <- as.vector(reticulate::py_to_r(np$matmul(np$ascontiguousarray(z),array(genotype_weight))))
  e <- z
  for (j in pool_rows) {
    average <- Reduce("+",as.data.frame(z[,j]))/length(j)
    e[,j] <- z[,j]-average
  }
  e <- e-outer(effect,as.numeric(mutant)-.5)
  rss <- as.vector(reticulate::py_to_r(np$sum(np$ascontiguousarray(e*e),axis=1L)))
  se <- sqrt(rss/(df_library*3))
  stopifnot(max(abs(effect-q$effect),abs(se-q$se))<1e-12)
  q$effect <- effect
  q$se <- se
  q$lo <- effect-t_library*se
  q$hi <- effect+t_library*se
  q
}
mean_ratio <- function(v) {
  q <- constraint_effect(linearized(v))
  q$base <- Reduce("+",as.data.frame(v[,!mutant,drop=FALSE]))/sum(!mutant)
  q$case <- Reduce("+",as.data.frame(v[,mutant,drop=FALSE]))/sum(mutant)
  stopifnot(max(abs(q$effect-log2(q$case/q$base)))<1e-10)
  for (batch_name in names(pool_rows)) {
    j <- pool_rows[[batch_name]]
    q[[tolower(batch_name)]] <- log2(rowMeans(v[,j[mutant[j]]])/rowMeans(v[,j[!mutant[j]]]))
  }
  q
}

# Choose marker membership on the training series, but evaluate the
# profiles from the comparison series. The pooled sensitivity reuses both.
model_panels <- function(inputs,spec) {
  d <- inputs$reference[[spec$reference]]
  arm <- if (spec$markers=="published") "fixed" else spec$train
  marker <- d$kind %in% marker_families[[spec$markers]] & d$arm==arm
  target <- d$kind=="target" & d$split==spec$split
  d <- d[d$mode==spec$mode & (marker | target),]
  keys <- ifelse(d$kind=="target",d$name,paste(d$kind,d$name,sep="/"))
  stopifnot(!anyDuplicated(keys),all(c(primary_targets,other_targets) %in% keys))
  values <- inputs$bulk[[spec$assay]][d$panel_id+1L,,drop=FALSE]
  profile <- data.frame(d,mean_ratio(values))
  rownames(profile) <- rownames(values) <- keys
  list(d=profile,v=values)
}

# Bounds refer to one marker at a time, or to a Bonferroni family of all
# marker rows included in the current model, with nine residual df.
allowance <- function(d,rule) {
  if (rule=="point") return(rep(0,nrow(d)))
  n <- switch(rule,marginal=1,simultaneous=nrow(d),stop("Unknown rule ",rule))
  critical <- reticulate::import("scipy.stats")$t$ppf(1-.025/n,df_library)
  stopifnot(abs(critical-qt(1-.025/n,df_library))<1e-9)
  critical*d$se
}
expected_fold <- function(profile,control,mutant) {
  c <- as.vector(profile%*%control)
  m <- as.vector(profile%*%mutant)
  stopifnot(all(c>0),all(m>0))
  log2(m/c)
}

# Compare alternate class sets, marker definitions, visibility rules and count definitions.
alternative_models <- function(arm) {
  classes <- c("states","fine_bg","states_bg","mature","granule","no_rare")
  markers <- c("specific","bright","distal","pair","no_similar","published")
  contexts <- c("buffer","wide","partial","distant")
  rules <- c("end_dup","end_short","end_long","end_raw","mid")
  rbind(specification(train=arm,classes=classes),specification(train=arm,markers=markers),
        specification(train=arm,mode=contexts),specification(train=arm,assay=rules))
}
