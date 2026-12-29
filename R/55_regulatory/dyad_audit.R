# 55_regulatory/dyad_audit.R
# Start independently at the observed CpG counts. A window's positive
# mass will be divided over its represented dyads before any pooling.
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
audit_data <- function(audit="55_regulatory/audit") {
  x <- readRDS(file.path(audit,"dyads.rds"))
  windows <- readRDS(file.path(audit,"windows.rds"))
  x$window <- match(x$site,windows$site)
  x$windows <- windows
  x$chrom <- match(windows$chrom[x$window],autosomes)
  x$arm <- windows$flag_both[x$window]
  x$n <- windows$n[x$window]
  x$depth <- x$counts[, ,3]+x$counts[, ,4]
  x$values <- list(mc=100*x$counts[, ,1]/x$depth,hmc=100*x$counts[, ,2]/x$depth,
                   total=100*x$counts[, ,3]/x$depth)
  stopifnot(all(tabulate(x$window)==windows$n),!anyNA(x$chrom),
            all(diff(x$chrom*1e9+x$pos)>0),all(x$arm!=windows$flag_ac_loss[x$window]))
  x
}
# Infer the selection, third control and held-out outcome from library
# labels, independently of the array offsets used in 55a.
pool_roles <- function(row,libraries) {
  screen <- strsplit(row$name,"_",fixed=TRUE)[[1]][3]
  sex <- row$sex
  selected <- with(libraries,(stage=="P12" & endsWith(sample_id,paste0("-",substr(screen,1,1)))) |
                              (stage=="adult" & batch==as.integer(substr(screen,2,2))))
  control <- libraries$condition=="control"
  discovery <- which(selected & control)
  held <- which(!selected & toupper(substr(libraries$sex,1,1))==sex)
  third <- setdiff(which(!selected & control),held)
  stopifnot(paste(discovery-1L,collapse=",")==row$selection,
            all(third-1L==c(row$calibration_early,row$calibration_adult)),
            all(held-1L==c(row$held_early,row$held_early+4,row$held_adult,row$held_adult+4)),
            length(unique(c(discovery,held,third)))==10L)
  ref <- sort(c(discovery,third))
  list(screen=screen,sex=sex,held=held,early=ref[ref<=8L],late=ref[ref>8L])
}
# The source comparison calls positive windows KR, the remaining arm Ac.
# Sites in both groups were removed at nomination. The support here can
# still change when requiring additional assays.
subset_fit <- function(tab,role,mode,model) {
  keep <- paste0(tab$early,tab$adult)==role$screen & tab$test_sex==role$sex &
           tab$mode==mode & tab$model==model
  tab[keep, ]
}
audit_outcomes <- function(x,role) {
  v <- list()
  for (mark in names(x$values)) {
    y <- x$values[[mark]][,role$held]
    early <- y[,2]-y[,1]
    late <- y[,4]-y[,3]
    state <- list(P12_ctrl=y[,1],adult_ctrl=y[,3],adult_mut=y[,4],
                  P12=early,adult=late,interaction=late-early,normal=y[,3]-y[,1])
    v[paste(mark,names(state),sep="_")] <- state
  }
  do.call(cbind,v)
}
reference_profile <- function(x,role) {
  mean_three <- function(values,indices) (values[,indices[1]]+values[,indices[2]]+values[,indices[3]])/3
  cbind(ref_P12=mean_three(x$values$total,role$early),ref_adult=mean_three(x$values$total,role$late),
        ref_hmc_P12=mean_three(x$values$hmc,role$early),ref_hmc_adult=mean_three(x$values$hmc,role$late))
}
within_window <- function(v,x) v-as.vector(rowsum(v,x$window,reorder=FALSE))[x$window]/x$n
audit_checks <- function(x,profile,y,role) {
  reference <- cbind(profile,profile[,2]-profile[,1])
  control <- c("total_P12_ctrl","total_adult_ctrl","hmc_P12_ctrl","hmc_adult_ctrl","total_normal")
  labels <- c("P12","adult","P12h","adulth","normal")
  result <- list()
  # Center separately in the three-control reference and the held-out
  # control. A positive product detects repeatable variation within bins.
  for (j in 1:5) result[[paste0("cov_",labels[j])]] <-
     within_window(reference[,j],x)*within_window(y[,control[j]],x)
  for (age in c("P12","adult")) {
    j <- role$held[if (age=="P12") 1L else 3L]
    result[[paste0("depth_",age,"_ctrl")]] <- x$depth[,j]
    result[[paste0("depth_",age,"_mut")]] <- x$depth[,j+4L]
    result[[paste0("log2_depth_change_",age)]] <- log2(x$depth[,j+4L]/x$depth[,j])
  }
  result$pass5 <- 100*(rowSums(x$depth<5)==0L)
  do.call(cbind,result)
}
# Reallocate the mass over assayed positions within each represented
# window. A window with no observed CpGs contributes zero.
covered_mass <- function(x,weight,keep) {
  n <- tabulate(x$window[keep],nrow(x$windows))
  result <- numeric(length(weight))
  result[keep] <- weight[keep]*x$n[keep]/n[x$window[keep]]
  result
}
# Summarize either arm on exactly the same genomic omission. Rows in y
# are sites. A missing value is allowed only where the weight is zero.
summarize_dyads <- function(test,role,x,y,weight,cells=NA_integer_) {
  stopifnot(all(is.finite(y[weight>0, ,drop=FALSE])),min(weight)>=0)
  y[weight==0, ] <- 0
  quality <- estimates <- list()
  for (label in c("KR","Ac")) {
    w <- weight*(x$arm==(label=="KR"))
    mass <- as.vector(rowsum(w,x$window,reorder=FALSE))
    by_chr <- rowsum(cbind(w,y*w),x$chrom)
    stopifnot(nrow(by_chr)==19,sum(w)>0)
    totals <- jack_totals(by_chr)
    estimates[[label]] <- totals[,-1,drop=FALSE]/totals[,1]
    quality[[label]] <- data.frame(test,screen=role$screen,sex=role$sex,arm=label,
        dyads=sum(w>0),windows=sum(mass>0),ess_windows=sum(w)^2/sum(mass^2),
        max_window=max(mass)/sum(w),mass=sum(w),cells)
  }
  estimates$contrast <- estimates$KR-estimates$Ac
  list(quality=dplyr::bind_rows(quality),estimates=estimates)
}
# Convert a list of tests for each assignment to tables for reading,
# retaining all omission arrays so every interval can be inspected.
dyad_tables <- function(results,roles) {
  quality <- assignments <- effects <- list()
  for (test in names(results[[1]])) {
    parts <- lapply(results,"[[",test)
    stopifnot(length(parts)==8L,!any(vapply(parts,is.null,TRUE)))
    quality[[test]] <- dplyr::bind_rows(lapply(parts,"[[","quality"))
    for (arm in c("KR","Ac","contrast")) {
      values <- lapply(parts,function(p) p$estimates[[arm]])
      full <- do.call(rbind,lapply(values,function(a) a[1, ,drop=FALSE]))
      average <- Reduce("+",values)/8
      summary <- genomic_interval(average)
      names(summary)[2] <- "estimate"
      key <- paste(test,arm)
      effects[[key]] <- data.frame(test,arm,summary,smallest=apply(full,2,min),largest=apply(full,2,max),row.names=NULL)
      screen <- vapply(roles,"[[","","screen")
      sex <- vapply(roles,"[[","","sex")
      assignments[[key]] <- data.frame(test,arm,screen,sex,adult_batch=3L-as.integer(substr(screen,2,2)),
                                       full,row.names=NULL)
    }
  }
  list(assignments=dplyr::bind_rows(assignments),effects=dplyr::bind_rows(effects),support=dplyr::bind_rows(quality))
}
# An upper or lower third can split a tied group. Allocate its interval
# in the empirical distribution proportionately to intersection length.
thirds <- function(value,window) {
  z <- data.table::data.table(window,value=round(value*1e8)/1e8)
  n <- tabulate(window)
  preceding <- c(0,cumsum(n))[window]
  z$lower <- (data.table::frank(z,window,value,ties.method="min")-1-preceding)/n[window]
  z$upper <- (data.table::frank(z,window,value,ties.method="max")-preceding)/n[window]
  low <- 3*pmax(pmin(z$upper,1/3)-z$lower,0)/(z$upper-z$lower)
  high <- 3*pmax(z$upper-pmax(z$lower,2/3),0)/(z$upper-z$lower)
  stopifnot(max(abs(rowsum(cbind(low,high),window)-n))<1e-7)
  list(low=low,high=high)
}
