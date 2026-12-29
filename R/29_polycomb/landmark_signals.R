# 29_polycomb/landmark_signals.R
# Each local window and every pair of flanks uses the same sample panels.
# The marker set is fixed before choosing the locations to summarize.
source("shared/measurements.R")
source("shared/precision.R")
panel_marks <- list(
  adult=c("me3","ac","ub","atac","ring","k36me2","k36me3","zac","zub","z","k4","k27me1","gst"),
  P12=c("me3","ac","ub","k4"),early=c("zac","zub","z"))
panels <- list(ub=c("body","core","near","local"),ac=c("body","core","near","local"),
   atac=c("body","core","near","local"),genes=c("body","tss"))
histone_key <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[role %in% c("primary","reference")]
dna_key <- fread("01_measurements/tables/evoc_samples.tsv",select=c("sample_id","stage","condition"))
dna_fields <- as.vector(rbind(paste0(dna_key$sample_id,"_mc"),paste0(dna_key$sample_id,"_hmc")))
stopifnot(length(dna_fields)==32L,!anyDuplicated(dna_fields))
track_key <- function(age,antibody,group) {
  histone_key[stage==age & mark==antibody & condition==group,track]
}
histone_fields <- unlist(lapply(names(panel_marks),function(age) {
  unlist(lapply(panel_marks[[age]],function(antibody) {
    c(track_key(age,antibody,"ctrl"),track_key(age,antibody,"mut"))
  }))
}),use.names=FALSE)
stopifnot(!anyDuplicated(histone_fields))

# Keep each operation interpretable in R. The source log2 implementation
# and summation order preserve strict sign tests on near-zero contrasts.
ordered_mean <- function(x) {
  if (!ncol(x)) stop("No libraries for a requested measurement")
  Reduce("+",as.list(as.data.frame(x)))/ncol(x)
}
signal_log <- function(x) {
  np <- reticulate::import("numpy",convert=FALSE)
  y <- as.numeric(reticulate::py_to_r(np$log2(as.numeric(1+x))))
  dim(y) <- dim(x)
  y
}
# The first result is the mean of individual log2(1 + signal) values.
# The second is the arithmetic mean of the original heights. A contrast
# always subtracts the control from the mutant. The two me3 splits use
# nominal tracks 1–2, then 3–4, within each condition.
histone_summary <- function(x,antibody,controls,mutants) {
  c0 <- as.matrix(x[,controls,with=FALSE])
  lc <- signal_log(c0)
  values <- list(c=ordered_mean(lc),lc=ordered_mean(c0))
  if (length(mutants)) {
    m0 <- as.matrix(x[,mutants,with=FALSE])
    lm <- signal_log(m0)
    values$m <- ordered_mean(lm)
    values$lm <- ordered_mean(m0)
    values$d <- values$m-values$c
    values$ld <- values$lm-values$lc
    values$av <- (values$c+values$m)/2
    if (antibody=="me3") {
      stopifnot(ncol(c0)==4L,ncol(m0)==4L)
      values$a_c <- ordered_mean(lc[,1:2,drop=FALSE])
      values$a_m <- ordered_mean(lm[,1:2,drop=FALSE])
      values$a_d <- values$a_m-values$a_c
      values$b_c <- ordered_mean(lc[,3:4,drop=FALSE])
      values$b_m <- ordered_mean(lm[,3:4,drop=FALSE])
      values$b_d <- values$b_m-values$b_c
    }
  }
  as.data.table(lapply(values,float32))
}
mark_means <- function(x) {
  pieces <- list()
  for (age in names(panel_marks)) for (antibody in panel_marks[[age]]) {
    controls <- track_key(age,antibody,"ctrl")
    mutants <- track_key(age,antibody,"mut")
    control_only <- age=="P12" && antibody=="k4"
    stopifnot(length(controls)>0L,length(mutants)==if (control_only) 0L else length(controls))
    values <- histone_summary(x,antibody,controls,mutants)
    prefix <- if (age=="adult") antibody else paste0("e_",antibody)
    setnames(values,paste0(prefix,"_",names(values)))
    pieces[[prefix]] <- values
  }
  do.call(cbind,unname(pieces))
}

# DNA uses the fraction at common CpGs, unweighted across each set
# of four biological pools. 'share' is h/(m+h) after averaging.
# If there is no common site or m+h is zero, the share is undefined.
dna_means <- function(x) {
  output <- list()
  for (age in c("adult","P12")) {
    prefix <- if (age=="adult") "" else "e_"
    for (group in c("control","mutant")) {
      sample <- dna_key[stage==age & condition==group,sample_id]
      stopifnot(length(sample)==4L)
      suffix <- if (group=="control") "_c" else "_m"
      m <- ordered_mean(x[,paste0(sample,"_mc"),with=FALSE])
      h <- ordered_mean(x[,paste0(sample,"_hmc"),with=FALSE])
      total <- m+h
      output[[paste0(prefix,"mc",suffix)]] <- m
      output[[paste0(prefix,"hmc",suffix)]] <- h
      output[[paste0(prefix,"sum",suffix)]] <- total
      output[[paste0(prefix,"share",suffix)]] <- fifelse(total>0,h/total,NA_real_)
    }
    for (base in paste0(prefix,c("mc","hmc","sum","share"))) {
      control <- output[[paste0(base,"_c")]]
      mutant <- output[[paste0(base,"_m")]]
      output[[paste0(base,"_d")]] <- mutant-control
      output[[paste0(base,"_av")]] <- (mutant+control)/2
    }
  }
  as.data.table(lapply(output,float32))
}
