# 27_esc/esc_assignments.R
# Define the selecting and checking observations. Pair by replicate
# first, then test alternatives on precisely the same count matrix.
esc_choices <- function(panel) {
  d <- panel$sites
  ub <- rowMeans(esc_change(panel,"ub"))
  rx <- esc_change(panel,"ub",scale="rx")
  active_cut <- median(ub[d$active & !d$held])
  intergenic_cut <- median(ub[d$quiet & !d$held])
  data.table(row=d$row,ub_change=ub,active_cut,intergenic_cut,
       active_upper=d$active & ub>=active_cut,
       active_all=d$active,intergenic_upper=d$quiet & ub>=intergenic_cut,
       intergenic_all=d$quiet,clean_all=!d$masked,
       active_calibrated=d$active & rowSums(rx>0)==ncol(rx))
}

# Two independent EV pair responses, crossed mutant partners, and
# replicate differences within a single genotype as a negative control.
esc_scores <- function(panel,comparison="EV") {
  pair <- paired_rows(panel,comparison,"di")
  stopifnot(nrow(pair)==2L)
  a <- scaled_signal(panel,pair$first,"cpm",.5)
  b <- scaled_signal(panel,pair$second,"cpm",.5)
  direct <- ratio_log2(b/a)
  exchange <- ratio_log2(b[,2:1]/a)
  stopifnot(max(abs(rowMeans(direct)-rowMeans(exchange)))<1e-8,
            max(abs(direct-(ratio_log2(b)-ratio_log2(a))))<1e-8)
  list(actual=direct,exchange=exchange,
       baseline_replicates=ratio_log2(cbind(a[,2L]/a[,1L],b[,2L]/b[,1L])),
       perturbed_replicates=ratio_log2(cbind(b[,2L]/b[,1L],a[,2L]/a[,1L])))
}

# The original EV cohort has no independent quantitative acetylation
# assay. Keep WT peak indicators and sequence features. The no_ub arm
# also omits the WT ub peak indicator, along with the four ub profiles.
esc_design <- function(panel,method,split) {
  d <- panel$sites
  if (method=="raw") return(matrix(numeric(),nrow(d),0L))
  columns <- c("gc_prop","cg_log","island","genic","coding","promoter","wt_ac","wt_me3")
  if (method!="no_ub") columns <- c(columns,"wt_ub")
  x <- as.data.frame(d[,..columns])
  x$gc_prop_sq <- x$gc_prop^2
  x$cg_log_sq <- x$cg_log^2
  if (method!="no_ub") {
    markers <- if (method %in% c("input","initial")) c("ub","input") else "ub"
    for (marker in markers) for (cell in c("vec_wt","vec_ko")) {
      ids <- libraries_for(panel,cell,marker)
      for (j in seq_along(ids)) {
        key <- paste(cell,marker,j-1L,sep="_")
        x[[key]] <- scaled_signal(panel,ids[j],"cpm")[,1L]
        x[[paste0(key,"_log")]] <- panel$log[,ids[j]]
      }
    }
  }
  # The initial-level sensitivity uses WT from the checking pair.
  # That comparison cannot claim independence of the check.
  if (method=="initial") {
    j <- libraries_for(panel,"vec_wt","di")[3L-split]
    x$other_control <- scaled_signal(panel,j,"cpm")[,1L]
    x$other_control_log <- panel$log[,j]
    x$other_control_sq <- x$other_control_log^2
  }
  structure <- sort(unique(d$chrom),method="radix")
  for (chr in structure[-1L]) x[[chr]] <- as.integer(d$chrom==chr)
  stopifnot(!anyDuplicated(names(x)))
  data.matrix(x)
}

# Select the two inclusive outer quartiles before estimating overlap
# probabilities. Return the complete weights, eligible counts, covariate
# diagnostics, and the independent or deliberately shared validation.
fit_esc <- function(panel,mask,scores,method,j) {
  selection <- scores[,j]
  validation <- scores[,3L-j]
  cuts <- quantile(selection[mask],c(.25,.75),names=FALSE)
  if (cuts[1L]>=cuts[2L]) balance_failure("Overlapping thresholds")
  upper <- mask & selection>=cuts[2L]
  lower <- mask & selection<=cuts[1L]
  use <- upper | lower
  design <- esc_design(panel,method,j)
  fit <- overlap_weights(upper[use],design[use,,drop=FALSE])
  weights <- matrix(0,nrow(design),2L,dimnames=list(NULL,c("high","low")))
  weights[use,] <- cbind(fit$high,fit$low)
  effective <- 1/colSums(weights^2)
  if (min(effective)<20L) balance_failure("Fewer than 20 effective positions")
  contrast <- weights[,1L]-weights[,2L]
  ub <- rowMeans(esc_change(panel,"ub"))
  residual <- sum(contrast*ub)
  if (!method %in% c("raw","no_ub")) stopifnot(abs(residual)<1e-7)
  info <- data.table(split=j,n=sum(mask),cut1=cuts[1L],cut3=cuts[2L],upper=sum(upper),lower=sum(lower),
          ess_high=effective[1L],ess_low=effective[2L],max_smd=max(0,abs(fit$balance$weighted_smd)),
          selection_contrast=sum(contrast*selection),check_value=sum(contrast*validation),ub_change=residual,
          check_correlation=cor(selection[mask],validation[mask],method="spearman"),check_independent=method!="initial")
  setnames(info,"check_value","repeat")
  choices <- data.table(row=which(use)-1L,arm=fifelse(upper[use],"upper","lower"),
           threshold_tie=selection[use]==cuts[1L] | selection[use]==cuts[2L],p=fit$probability,
           selected=selection[use],checked=validation[use],high=weights[use,1L],low=weights[use,2L])
  list(weights=weights,info=info,selected=choices,balance=fit$balance,kept=fit$kept,iterations=fit$iterations)
}

# The non-50 kb panels test the local adjustment on three populations.
# At 50 kb the additional choices include calibration, swapped pairs,
# a control-control comparison and a design with no ub measurement.
esc_tests <- function(width,mode) {
  baseline <- c("active_upper","intergenic_upper","active_all")
  plan <- data.table(selection=baseline,method="local",setting="actual")
  if (width==50L && mode=="all") {
    plan <- rbind(plan,data.table(selection=rep(baseline,each=3L),
                       method=rep(c("input","initial","raw"),3L),setting="actual"),
          data.table(selection="active_all",method="no_ub",setting="actual"),
          data.table(selection="active_upper",method="local",
                     setting=c("exchange","baseline_replicates","perturbed_replicates")),
          data.table(selection=c("active_calibrated","clean_all","intergenic_all"),
                     method="local",setting="actual"))
  }
  plan[,model:=fifelse(setting=="actual",method,setting)]
  plan[,required:=fifelse(setting %in% c("actual","exchange"),2L,1L)]
  plan
}
