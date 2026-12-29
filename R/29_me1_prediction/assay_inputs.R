# 29_me1_prediction/assay_inputs.R
# 'initial' contains me1, both ages of me3 and acetylation.
# 'ub' adds adult H2AK119ub. 'normal' adds the independent
# P94 versus P12 H3K27me1 reference. 'all' includes both.
source("29_coding/block_measurements.R")
prediction_root <- "29_me1_prediction/tables"
phases <- c("initial","ub","normal","all")
versions <- list(initial=character(),ub="ub",normal="normal",all=c("ub","normal"))
initial_marks <- c("early","adult","me1","ac")
coding_path <- function(assay) {
  if (assay=="ub") file.path(study_tables,"extension") else study_tables
}
block_features <- function(phase) {
  if (phase=="initial") file <- file.path(study_tables,"me1_within_initial_data.tsv.gz") else
     file <- file.path(study_tables,"extension/me1_within_all_data.tsv.gz")
  d <- fread(file,dec=".")
  for (mark in setdiff(c("ub","normal"),versions[[phase]])) {
    exclude <- grep(paste0("^",mark,"_"),names(d),value=TRUE)
    if (length(exclude)) d[,(exclude):=NULL]
  }
  d
}
# Coding counts use a half-fragment offset *before* division by
# autosomal depth and retained kb. The adult and early me3, and
# adult me1 estimates also retain separate collection halves.
count_profiles <- function(d,assay,policy="map30") {
  file <- file.path(coding_path(assay),paste0("coding_",assay,"_"))
  samples <- fread(paste0(file,"libraries.tsv"))
  counts <- fread(paste0(file,"counts.tsv.gz"))[scope=="coding" & mode==policy]
  y <- counts[match(d$id,id)]
  n <- nrow(samples)%/%2L
  groups <- if (assay=="normal") c("P12","P94") else c("ctrl","mut")
  stopifnot(identical(y$id,d$id),all(y$bp==d$retained_bp),!anyDuplicated(counts$id),
            identical(samples$condition,rep(groups,each=n)),all(samples$rep==seq_len(n)))
  observed <- as.matrix(y[,samples$key,with=FALSE])
  logged <- historical_log(sweep((observed+.5)*1e9,2L,samples[[policy]],"/")/d$retained_bp)
  model_id <- paste0("coding_",policy,"_depth_main")
  fit <- fread(paste0(file,"models.tsv.gz"),dec=".")[model==model_id]
  stopifnot(!anyDuplicated(fit$id))
  value <- data.table(ctrl=rowMeans(logged[,seq_len(n)]),effect=group_change(logged),
            count=rowMeans(observed),fit=fit$logFC[match(d$id,fit$id)])
  if (assay %in% c("me1","early","adult")) {
    if (policy=="map30") stopifnot(isTRUE(all.equal(value$fit,d[[assay]],tolerance=1e-8)))
    for (tag in names(halves)) {
      i <- halves[[tag]]
      half_change <- group_change(logged[,i])
      if (policy=="map30")
        stopifnot(max(abs(half_change-d[[paste0(assay,"_delta_",tag)]]))<1e-8)
      value[,(paste0(c("effect_","baseline_"),tag)):=list(half_change,rowMeans(logged[,i[1:2]]))]
    }
  }
  setnames(value,paste0(assay,"_",names(value)))
  value
}
