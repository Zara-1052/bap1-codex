# 82_spatial_matches/response_design.R
# Separate date roles for the two marks. Compare four disjoint
# responses on acetylation peaks with fixed definitions from 80m.
source("81_joint_sites/mark_profiles.R")
match_root <- "82_spatial_matches"
match_tables <- file.path(match_root,"tables")
match_inputs <- file.path(match_root,"inputs")
match_fits <- file.path(match_root,"fits")
responses <- c("neither","U","A","both")
supports <- c("main","distal","full","strict","one_peak")
specifications <- c("group","rank")
read_rotations <- function() read.delim(file.path(match_tables,"rotations.tsv"))
# Permutations of 3 or 4 distinct dates, preserving the input order.
date_orders <- function(days) {
  if (length(days)==1L) return(matrix(days,1L))
  do.call(rbind,lapply(seq_along(days),function(j) cbind(days[j],date_orders(days[-j]))))
}

# Raw signals enter as (count + 0.5) per million readable fragments,
# tracks as the original signal with 0.05 added after averaging.
# Use the original vector logarithm to reproduce the optimizer inputs.
log_values <- function(x,base=2) {
  np <- reticulate::import("numpy",convert=FALSE)
  y <- np$array(as.numeric(x))
  array_from_file(switch(as.character(base),"2"=np$log2(y),"e"=np$log(y),"1p"=np$log1p(y)))
}
control_and_difference <- function(x,m,shift) {
  level <- function(gt) {
    ids <- which(m$gt==gt)
    stopifnot(length(ids)>0)
    value <- Reduce("+",lapply(ids,function(i) x[,i]))/length(ids)
    log_values(value+shift)
  }
  ctrl <- level("ctrl")
  mutant <- level("mut")
  list(C=ctrl,D=mutant-ctrl)
}
# Return one row per requested element. Retain the combined signal
# and also signals for each adult H2AK119ub and H3K27ac date.
element_signals <- function(d,meta,rows) {
  arms <- sort(unique(meta$arm[meta$main]),method="radix")
  output <- list()
  for (arm in arms) {
    m <- meta[meta$main & meta$arm==arm, ]
    f <- as.matrix(d[rows,m$name])
    stopifnot(length(unique(m$kind))==1L)
    raw <- m$kind[1]=="count"
    if (raw) f <- sweep(f+.5,2,1e6/m$lib,"*")
    levels <- control_and_difference(f,m,if (raw) 0 else .05)
    output[paste0(arm,c("_C","_D"))] <- levels
    if (!arm %in% c("adult_ac","adult_ub")) next
    for (date in unique(m$collection)) {
      take <- m$collection==date
      levels <- control_and_difference(f[,take,drop=FALSE],m[take, ],0)
      output[paste0(arm,"_",date,c("_C","_D"))] <- levels
    }
  }
  data.frame(row=d$row[rows],as.data.frame(output,check.names=FALSE),check.names=FALSE)
}
# Match on the chromosome context, control T and H, coverage,
# visibility and independent chromatin features. Fold 0 uses the first
# suffix in both sexes, leaving the second suffix for outcomes.
normal_features <- function(r,mark,dna,fold,full=FALSE) {
  v <- list(logwidth=log_values(r$width,"e"),prom=as.numeric(r$prom),island=as.numeric(r$island),
            active25=log_values(r$active25,"1p"),atac=log_values(r$n_atac,"1p"))
  for (z in if (full) "full" else c("core","mid","outer")) {
    y <- dna[[z]]
    v[[paste0(z,"_cpg")]] <- log_values(y$nref,"1p")
    v[[paste0(z,"_gc")]] <- (as.numeric(y$nG)+y$nC)/y$width
    v[[paste0(z,"_coverage")]] <- y$nCG/y$nref
    v[[paste0(z,"_visible")]] <- y$readable/y$width
    for (age in c("p","a")) for (k in c("T","H")) {
      index <- (if (age=="p") 0L else 8L)+fold
      fields <- paste0(k,index+c(0L,2L))
      key <- paste0(z,age,k)
      value <- (y[[fields[1]]]+y[[fields[2]]])/2
      v[[key]] <- value
      if (k=="T") v[[paste0(key,"2")]] <- value^2
    }
  }
  for (z in if (full) "full" else c("core","outer"))
    for (arm in c("adult_atac","adult_k4","adult_k27","adult_k36me2"))
      v[[paste(z,arm,sep="_")]] <- mark[[z]][[paste0(arm,"_C")]]
  for (key in c("P12_ac_C","P12_ub_C","P12_k27_C")) v[[key]] <- mark$full[[key]]
  as.data.frame(v,check.names=FALSE)
}
concurrent_changes <- function(mark) {
  out <- list()
  for (z in c("core","mid","outer"))
    for (field in c("adult_atac_D","adult_k27_D","adult_k4_D","adult_k36me2_D"))
      out[[paste(z,field,sep="_")]] <- mark[[z]][[field]]
  as.data.frame(out)
}
# Calibration supplies control levels. Hold back the changes and
# test-date levels as diagnostics. Both are still relative measurements.
date_features <- function(rotation,mark,full=FALSE) {
  baseline <- checks <- list()
  for (m in c("ub","ac")) {
    calibration <- rotation[[paste0("cal_",m)]]
    test <- rotation[[paste0("test_",m)]]
    for (z in main_bands) {
      column <- function(date,field) mark[[z]][[paste("adult",m,date,field,sep="_")]]
      if (z %in% c("outer","full")) baseline[[paste(z,m,sep="_")]] <- column(calibration,"C")
      for (field in c("C","D")) {
        checks[[paste(z,m,field,sep="_")]] <- column(test,field)
        checks[[paste(z,m,"cal",field,sep="_")]] <- column(calibration,field)
      }
    }
  }
  if (full) baseline <- baseline[c("full_ac","full_ub")]
  list(controls=as.data.frame(baseline),diagnostics=as.data.frame(checks))
}
balance_inputs <- function(mask) {
  support <- panel_masks()
  r <- read_panel_map()
  take <- which(support[[mask]])
  stopifnot(identical(r$row,support$row),all(r$row[take]==r$ref[take]))
  read <- function(name) readRDS(file.path(match_inputs,paste0(name,".rds")))
  mark <- setNames(lapply(main_bands,function(z) read(paste0("signal_",z))[take, ]),main_bands)
  stopifnot(all(vapply(mark,function(x) identical(x$row,r$row[take]),TRUE)))
  fixed <- lapply(0:1,function(fold) {
    type <- if (mask=="full") "full" else "bands"
    d <- read(paste0(type,"_",fold))
    i <- match(r$row[take],d$row)
    stopifnot(!anyNA(i))
    d[i,setdiff(names(d),"row")]
  })
  list(row=r$row[take],fixed=fixed,mark=mark,changes=concurrent_changes(mark))
}
# The specification selects the categorical or percentile rule. The
# original row order must be kept through the fit and the date check.
selected_peaks <- function(s,rows,spec,split) {
  use <- s$split==split & s$ref %in% rows & s[[spec]] %in% responses
  x <- data.frame(row=s$ref[use],group=s[[spec]][use])
  stopifnot(!anyDuplicated(x$row),setequal(x$group,responses))
  x$index <- match(x$row,rows)
  x
}
