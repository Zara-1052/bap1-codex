# verification/chromatin/check_27n.R
# Translate the independent log-subtraction and direct chromosome recount
# from conway_check.R. Its original 1e-10 boundary guard is retained only
# for the alternate formula. Exact membership was tested in check_27jl.R.
# Library and model differences must satisfy the original 1e-7 bound.
# The joint decomposition additionally requires agreement within 1e-9.
# Working directory: research/R
# Rscript verification/chromatin/check_27n.R
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
# For the separately exercised one-pair contingency use the isolated
# 13-source reproduction from replay_27x.py. Preserve the default labels.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
tag <- if (coverage == 13L) "27x_" else "27_"
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
ref <- "../investigations/polycomb/results"
if (coverage == 13L) {
  test <- Sys.getenv("BAP1_ESC_13_REPLAY")
  stopifnot(nzchar(test), dir.exists(test))
  ref <- file.path(test, "study/results")
}
old <- ref
out <- "verification/chromatin"
read_ev <- function(folder,suffix) fread(file.path(root,folder,paste0("conway_ev_",suffix)))
meta <- read_ev("calibration","scales.tsv")
qc <- read_ev("counts","qc.tsv")
positions <- read_ev("calibration","50kb_counts.tsv.gz")
arms <- read_ev("selection","50_all_sites.tsv.gz")
assigned <- read_ev("selection","50_all_assignments.tsv")
effects <- read_ev("effects","50_all_effects.tsv.gz")
libraries <- read_ev("effects","50_all_samples.tsv.gz")
stopifnot(identical(meta$gsm,qc$gsm),all(qc$selected==2e6),all(positions$end-positions$start==50000L),
          all(positions$row==seq_len(nrow(positions))-1L))
raw <- as.matrix(positions[,meta$gsm,with=FALSE])
spike <- qc$mouse_only/qc$fly_only
control <- spike[match(qc$input,qc$gsm)]
stopifnot(max(abs(control-qc$control_ratio),abs(spike/control-qc$rx))<1e-7)
rx <- sweep(raw,2L,1e6/qc$fly_only/control,"*")
log_cpm <- log2(sweep(raw+.5,2L,1e6/qc$autosomes,"*"))
profile <- function(mark,cell) {
  i <- which(meta$cell==cell & meta$mark==mark)
  i[order(meta$rep[i])]
}
delta <- function(mark) log_cpm[,profile(mark,"vec_ko")]-log_cpm[,profile(mark,"vec_wt")]
ub <- rowMeans(delta("ub"))
k <- delta("di")
active <- positions$wt_ac & !positions$wt_me3
intergenic <- !positions$genic & !positions$wt_me3
reserved <- positions$chrom %in% paste0("chr",seq(3L,19L,by=4L))
stopifnot(all(active==positions$active),all(intergenic==positions$quiet),all(reserved==positions$held))
members <- estimates <- list()
for (subset in c("active_upper","intergenic_upper")) {
  ok <- if (subset=="active_upper") active else intergenic
  cutoff <- median(ub[ok & !reserved])
  possible <- ok & ub>=cutoff-1e-10
  certain <- ok & ub>cutoff+1e-10
  for (method in unique(arms$model)) {
    w <- matrix(0,nrow(raw),2L)
    for (j in 1:2) {
      row <- assigned[selection==subset & model==method & split==j]
      d <- arms[selection==subset & model==method & split==j]
      idx <- d$row+1L
      high <- d$high>0
      low <- d$low>0
      stopifnot(!anyDuplicated(idx),all(possible[idx]),sum(certain)<=row$n,row$n<=sum(possible),
            all(xor(high,low)),sum(high)==row$upper,sum(low)==row$lower,
            all(k[idx[high],j]>=row$cut3-1e-10),all(k[idx[low],j]<=row$cut1+1e-10))
      z <- d$high-d$low
      a <- sum(z*k[idx,j])
      b <- sum(z*k[idx,3L-j])
      deviation <- max(abs(c(a,b,sum(z*ub[idx]))-c(row$selection_contrast,row[["repeat"]],row$ub_change)))
      stopifnot(deviation<1e-7)
      w[idx,] <- w[idx,,drop=FALSE]+as.matrix(d[,.(high,low)])/2
      members[[paste(subset,method,j)]] <- data.table(scope=subset,recipe=method,split=j,
          possible_members=sum(possible),certain_members=sum(certain),n=row$n,assigned=a,held=b,max_error=deviation)
    }
    stopifnot(all(abs(colSums(w)-1)<1e-7))
    used <- rowSums(w)>0
    chr <- sort(unique(positions$chrom[used]))
    for (metric in c("ratio","meanlog","rx_difference")) {
      y <- switch(metric,ratio=raw,meanlog=log_cpm,rx_difference=rx)
      calculate <- function(take) {
        weight <- sweep(w[take,,drop=FALSE],2L,colSums(w[take,,drop=FALSE]),"/")
        x <- crossprod(weight,y[take,,drop=FALSE])
        if (metric=="ratio") log2(x[1L,]/x[2L,]) else x[1L,]-x[2L,]
      }
      complete <- calculate(used)
      previous <- libraries[selection==subset & model==method & summary==metric]
      ix <- match(meta$gsm,previous$gsm)
      gap <- max(abs(complete-previous$contrast[ix]))
      stopifnot(gap<1e-7)
      omitting <- vapply(chr,function(x)calculate(used & positions$chrom!=x),numeric(nrow(meta)))
      values <- cbind(complete,omitting)
      for (assay in c("tri","di","ub","input")) {
        first <- profile(assay,"vec_wt")
        second <- profile(assay,"vec_ko")
        z <- values[second,,drop=FALSE]-values[first,,drop=FALSE]
        terms <- list(EV=colMeans(z))
        if (length(first)==2L) terms <- c(terms,list(EV_1=z[1L,],EV_2=z[2L,]))
        for (name in names(terms)) {
          truth <- effects[selection==subset & model==method & summary==metric & mark==assay & contrast==name]
          observed <- terms[[name]][1L]
          leave <- terms[[name]][-1L]
          n <- length(leave)
          margin <- qt(.975,n-1L)*(n-1L)*sd(leave)/sqrt(n)
          error <- max(abs(c(observed,observed-margin,observed+margin,min(leave),max(leave))-
                      c(truth$estimate,truth$chr_low,truth$chr_high,truth$min_delete,truth$max_delete)))
          stopifnot(nrow(truth)==1L,error<1e-7)
          estimates[[paste(subset,method,metric,assay,name)]] <- data.table(scope=subset,
             recipe=method,method=metric,assay,contrast=name,estimate=observed,
             n_chromosomes=n,sample_gap=gap,maximum_error=error)
        }
      }
    }
  }
}
for (type in c("assignment","effect")) {
  fresh <- if (type=="assignment") rbindlist(members) else rbindlist(estimates)
  keys <- if(type=="assignment") c("scope","recipe","split") else c("scope","recipe","method","assay","contrast")
  numbers <- if(type=="assignment") c("assigned","held","max_error") else c("estimate","sample_gap","maximum_error")
  file <- paste0("conway_ev_",type,"_verification.tsv")
  write_precise(fresh,file.path(out,paste0(tag,file)))
  compare_tables(paste0(tag,"independent_",type),fresh,file.path(old,file),keys,numbers,1e-7)
}
if (coverage == 14L) for (type in c("checks","membership","omissions")) {
  file <- paste0("conway_ev_joint_",type,".tsv")
  table <- fread(file.path(root,"joint",file))
  keys <- if (type=="membership") "model" else c("model","selection","metric","contrast")
  values <- if(type=="membership") character() else setdiff(names(table),keys)
  compare_tables(paste0("27_joint_",type),table,file.path(old,file),keys,values,1e-9,
                 thresholds=setNames(rep(list(0),length(values)),values))
}
cat("Independent assignment and effect checks passed at coverage", coverage, "\n")
if (coverage == 14L) cat("Full two-pair additive-growth checks also passed.\n")
