# 27_esc/planned_esc.R
# The larger transfer design requires quantitative non-vector profiles.
# These functions are separate from the measured EV-only analysis. They
# use the same 5 kb and chromosome rules, with quantitative adjustments
# that cannot be computed from the published control peaks alone.

# Combine the 14 EV samples with local 27d2 full-reference assignments
# for all additional samples in the requested scope. Never substitute
# a missing control or infer a response from a peak file.
larger_panel <- function(roster,folder,width=50L,mode="all",phase,root="27_esc/tables") {
  grid <- readRDS(file.path(root,"regions/grid.rds"))
  windows <- readRDS(file.path(root,"regions",paste0(width,"kb.rds")))
  available <- readRDS(file.path(root,"calibration/ev_metadata.rds"))
  groups <- list()
  counts <- list()
  for (i in seq_len(nrow(roster))) {
    r <- roster[i]
    if (r$gsm %in% available$gsm) {
      groups[[i]] <- available[gsm==r$gsm,.(gsm,autosomes,mouse_only,fly_only,unique_endpoints,n_A,n_B)]
      counts[[i]] <- readRDS(file.path(root,"counts/full",paste0(r$gsm,".rds")))[,mode]
      next
    }
    extra <- readRDS(file.path(folder,"full",r$run_accession,"species.rds"))
    groups[[i]] <- extra$metrics[,.(gsm=r$gsm,autosomes,mouse_only,fly_only,unique_endpoints,
       n_A=sum(extra$blocks$auto[extra$blocks$stratum%%2L==0L]),
       n_B=sum(extra$blocks$auto[extra$blocks$stratum%%2L==1L]))]
    f <- extra$hits
    keep <- switch(mode,all=rep(TRUE,nrow(f)),distinct=!f$duplicate,
                   half_A=f$stratum%%2L==0L,half_B=f$stratum%%2L==1L)
    y <- integer(nrow(grid))
    for (j in 1:19) {
      ix <- which(grid$chrom==paste0("chr",j))
      positions <- f[keep & ch==j,left+(span-1L)%/%2L]
      y[ix] <- tabulate(positions%/%5000L+1L,nbins=length(ix))
    }
    counts[[i]] <- y
  }
  samples <- merge(roster[,.(gsm,cell,mark,origin,rep,input_gsm,run_accession,title,test_side,phase)],
                   rbindlist(groups),by="gsm",sort=FALSE)
  stopifnot(identical(samples$gsm,roster$gsm),all(samples$fly_only>0L))
  input <- samples[match(samples$input_gsm,gsm)]
  samples[,control_ratio:=input$mouse_only/input$fly_only]
  samples[,rx:=(mouse_only/fly_only)/control_ratio]
  samples[,spike_support:=pmin(fly_only,input$fly_only)]
  meta <- spike_factors(samples,mode)
  matrix <- do.call(cbind,counts)
  colnames(matrix) <- samples$gsm
  raw <- coarse_signal(grid,matrix,width)[!windows$masked,,drop=FALSE]
  storage.mode(raw) <- "double"
  sites <- windows[masked==FALSE]
  sites[,c("row","gc_prop","cg_log"):=list(.I-1L,gc/(width*1000),log1p(cg))]
  list(meta=meta,sites=sites,counts=raw,log=ratio_log2(sweep(raw+.5,2L,meta$cpm_factor,"*")),
       phase=phase,width=width,mode=mode,contrasts=fread(file.path(root,"sources/conway_pairs.tsv")))
}

larger_design <- function(panel,method,split,assignment="EV") {
  d <- panel$sites
  if (method=="raw") return(matrix(numeric(),nrow(d),0L))
  x <- as.data.frame(d[,.(gc_prop,cg_log,island,genic,coding,promoter,wt_ac,wt_me3,wt_ub)])
  add <- function(x,cell,mark) {
    indices <- libraries_for(panel,cell,mark)
    if (!length(indices)) balance_failure(paste("Missing quantitative control",cell,mark))
    for (i in seq_along(indices)) {
      key <- paste(cell,mark,i-1L,sep="_")
      x[[key]] <- scaled_signal(panel,indices[i],"cpm")[,1L]
      x[[paste0(key,"_log")]] <- panel$log[,indices[i]]
    }
    x
  }
  for (cell in c("vec_wt","vec_ko")) x <- add(x,cell,"ub")
  for (cell in c("wt","clone1","clone2")) x <- add(x,cell,"ac")
  x <- add(x,"wt","tri")
  for (k in c("gc_prop","cg_log","wt_tri_0_log","wt_ac_0_log")) x[[paste0(k,"_sq")]] <- x[[k]]^2
  if (method %in% c("input","initial","backgrounds")) {
    for (cell in c("vec_wt","vec_ko","wt")) x <- add(x,cell,"input")
  }
  if (method %in% c("initial","backgrounds")) {
    j <- libraries_for(panel,"vec_wt","di")[3L-split]
    x$held_ctrl <- scaled_signal(panel,j,"cpm")[,1L]
    x$held_ctrl_log <- panel$log[,j]
    x$held_ctrl_log_sq <- x$held_ctrl_log^2
  }
  if (method=="backgrounds") {
    stopifnot(panel$phase %in% c("aj","all"))
    conditions <- c("wt","clone1","clone2","rescued","c91s","aj","ajb")
    if (panel$phase=="all") conditions <- c(conditions,"tcf","tcfb","pcl","pclb")
    for (cell in conditions) x <- add(x,cell,"ub")
  }
  if (method=="both_ub") for (cell in c("rescued","c91s")) x <- add(x,cell,"ub")
  if (method=="omit_reference") x <- x[,!startsWith(names(x),"wt_tri_")]
  if (method=="no_ub") x <- x[,!grepl("(^wt_ub$|_ub_)",names(x))]
  if (method=="pooled") {
    pair <- paired_rows(panel,assignment,"di")
    ix <- c(pair$first,pair$second)
    x$pooled_di_cpm <- rowMeans(scaled_signal(panel,ix,"cpm"))
    x$pooled_di_log <- rowMeans(panel$log[,ix])
    x$pooled_di_cpm_sq <- x$pooled_di_cpm^2
    x$pooled_di_log_sq <- x$pooled_di_log^2
  }
  for (chr in sort(unique(d$chrom),method="radix")[-1L]) x[[chr]] <- as.integer(d$chrom==chr)
  data.matrix(x)
}

# The original design always uses the EV score for its primary fits.
# Rescue assignment and within-genotype sorting are separate challenges.
larger_fit <- function(panel,mask,method,assignment="EV",kind="actual",challenge=FALSE) {
  scores <- esc_scores(panel,assignment)[[kind]]
  if (challenge && sum(mask)<80L) balance_failure("Fewer than 80 eligible windows")
  needed <- if (kind %in% c("actual","exchange")) 2L else 1L
  pieces <- check <- list()
  for (j in seq_len(needed)) {
    score <- scores[,j]
    other <- scores[,3L-j]
    cuts <- quantile(score[mask],c(.25,.75),names=FALSE)
    if (cuts[2L]<=cuts[1L]) balance_failure("Inseparable thresholds")
    high <- mask & score>=cuts[2L]
    low <- mask & score<=cuts[1L]
    selected <- high | low
    design <- larger_design(panel,method,j,assignment)
    fit <- overlap_weights(high[selected],design[selected,,drop=FALSE])
    w <- matrix(0,nrow(panel$sites),2L)
    w[selected,] <- cbind(fit$high,fit$low)
    effective <- 1/colSums(w^2)
    if (challenge && min(effective)<20) balance_failure("Fewer than 20 effective windows")
    compare <- w[,1L]-w[,2L]
    check[[j]] <- data.table(split=j,cut1=cuts[1L],cut3=cuts[2L],n=sum(mask),upper=sum(high),lower=sum(low),
       ess_high=effective[1L],ess_low=effective[2L],smd=max(0,abs(fit$balance$weighted_smd)),
       selected=sum(compare*score),checked=sum(compare*other),rho=cor(score[mask],other[mask],method="spearman"),
       held_independent=!method %in% c("initial","backgrounds","pooled"),
       repeat_high_positive=sum(other[high]>0),repeat_low_positive=sum(other[low]>0),
       ub_change=sum(compare*rowMeans(esc_change(panel,"ub"))))
    pieces[[j]] <- w
  }
  list(weights=Reduce("+",pieces)/needed,diagnostics=rbindlist(check),parts=pieces)
}

# For paired sensitivity differences use the same chromosome omission
# on both estimates. In the repeat exclusion, remove only sites and
# leave selection unchanged. Recheck effective sizes and concentration.
compare_planned <- function(panel,weights,eligible=rep(TRUE,nrow(weights)),repeat_exclusion=FALSE) {
  w <- weights*eligible
  mass <- colSums(w)
  if (repeat_exclusion && min(mass)<.15) balance_failure("Less than 15 percent of one arm remains")
  w <- sweep(w,2L,mass,"/")
  effective <- 1/colSums(w^2)
  if (repeat_exclusion && (min(effective)<20 || max(rowsum(w,panel$sites$chrom))>.8))
    balance_failure("Fewer than 20 effective windows or excess single-chromosome support")
  values <- list()
  for (metric in c("ratio","meanlog")) {
    y <- if(metric=="ratio") panel$counts else panel$log
    a <- group_means(y,w[,1L],panel$sites$chrom)
    b <- group_means(y,w[,2L],panel$sites$chrom)
    if (metric=="ratio" && min(a,b)<=0) balance_failure("zero weighted mean after omission")
    scores <- panel_changes(panel,if(metric=="ratio")log2(a/b) else a-b)
    for (assay in names(scores)) {
      estimates <- scores[[assay]]
      values[[paste(metric,assay)]] <- data.table(summary=metric,assay=assay,
             outcome=rep(colnames(estimates),each=nrow(estimates)),
             chromosome=rep(rownames(estimates),ncol(estimates)),response=as.vector(estimates))
    }
  }
  list(estimates=rbindlist(values),effective=effective,mass=mass,weights=w,
       ub_imbalance=sum((w[,1L]-w[,2L])*rowMeans(esc_change(panel,"ub"))))
}
change_interval <- function(case,baseline=NULL) {
  if (!is.null(baseline)) {
    case <- merge(case,baseline,by=c("summary","assay","outcome","chromosome"),suffixes=c("","_baseline"))
    case[,response:=response-response_baseline]
  }
  case[,{
    estimate <- response[chromosome=="all"]
    deleted <- response[chromosome!="all"]
    limits <- omission_bounds(estimate,deleted)
    list(estimate=estimate,low=limits[1L],high=limits[2L],min_delete=min(deleted),max_delete=max(deleted))
  },by=.(summary,assay,outcome)]
}
