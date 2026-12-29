# 19_long_genes/control_rotation.R
# Shared split-control comparison. Worked example in 19g, and 19h swaps
# the train and evaluation resolutions on the same eligible genes.
source("19_long_genes/matching.R")
adult_measures <- c("enh","gene","enh_gene","PC1","ac","atac","ub","exons","mc","hmc","total","share")
base_features <- c("enh","PC1","ac","atac","ub","exons","mc","hmc")

# The explicit suffix identifies groups across genotype within each assay.
# It carries no animal linkage across assays. For DNA use sex and batch,
# numbered in first-appearance order. Group adult RNA by shared metadata.
rotation_numbers <- function(a) {
  if (a$name == "exons") {
    meta <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
    m <- meta[match(a$labels,meta$accession), ]
    number <- as.integer(sub(".*([0-9])$","\\1",m$public_name))
    stopifnot(all(m$stage == "adult"),all((m$condition == "mut") == a$mutant),
              nrow(unique(data.frame(number,m[c("age_days","sex")]))) == length(unique(number)))
  } else if (a$name %in% c("mc","hmc","total","share")) {
    d <- readRDS("01_measurements/tables/library_qc.rds")
    m <- d[match(a$labels,d$sample_id), ]
    key <- paste(m$sex,m$batch,sep = "_")
    number <- match(key,unique(key))
  } else number <- as.integer(sub(".*([0-9])$","\\1",a$labels))
  stopifnot(all(table(number,a$mutant) == 1L),identical(sort(unique(number)),seq_len(length(number)/2)))
  number
}
modality <- function(key) {
  if (key %in% c("enh","gene","enh_gene","PC1")) "hic"
  else if (key %in% c("mc","hmc","total","share")) "cg" else key
}

# A rotation draws half of each assay's control groups, rounded down,
# to define its baseline. Exclude the correspondingly numbered mutant.
# Hi-C measures all share one draw. The four DNA measures share another.
rotate_controls <- function(data,assays,runs = 24L,seed = 1073L) {
  np <- reticulate::import("numpy",convert = FALSE)
  rng <- np$random$default_rng(seed)
  selected <- setNames(assays[paste0("adult_",adult_measures)],adult_measures)
  numbers <- lapply(selected,rotation_numbers)
  left <- data$main & data$panel == "Brd"
  right <- data$main & data$panel == "Etv"
  external <- entropy_weights(data[external_terms],left,right)
  table <- data[c("gid","panel")]
  support <- assignments <- detail <- checks <- list()
  for (run in seq_len(runs)-1L) {
    partitions <- baseline <- held <- change <- list()
    for (key in adult_measures) {
      a <- selected[[key]]
      family <- modality(key)
      if (is.null(partitions[[family]])) {
        n <- as.integer(ncol(a$x)/2)
        train_n <- as.integer(max(1L,n %/% 2L))
        selected_ids <- rng$choice(n,size = train_n,replace = FALSE)
        partitions[[family]] <- as.integer(reticulate::py_to_r(selected_ids))+1L
      }
      train <- numbers[[key]] %in% partitions[[family]]
      baseline[[key]] <- library_mean(a$x[,train & !a$mutant,drop = FALSE])
      held[[key]] <- library_mean(a$x[,!train & !a$mutant,drop = FALSE])
      change[[key]] <- library_mean(a$x[,!train & a$mutant,drop = FALSE])-held[[key]]
      roles <- ifelse(train,ifelse(a$mutant,"omit","baseline"),ifelse(a$mutant,"case","control"))
      assignments[[length(assignments)+1L]] <- data.frame(run,measure = key,sample = a$labels,role = roles)
    }
    design <- data[external_terms]
    for (key in base_features) design[[paste0("control_",key)]] <- baseline[[key]]
    weight <- entropy_weights(design,left,right)
    support[[run+1L]] <- data.frame(run,weight_support(weight))
    table[[paste0("rotation_",run)]] <- weight
    keep <- weight != 0
    x <- as.matrix(design[keep, ])
    spread <- sqrt(colMeans(sweep(x,2,colMeans(x),"-")^2))
    difference <- drop(crossprod(weight[keep],x))/spread
    stopifnot(max(abs(difference)) < 1e-6)
    checks[[run+1L]] <- data.frame(run,covariate = colnames(x),standardized_difference = difference)
    weights <- list(external = external,plus_lab = weight)
    for (key in adult_measures) for (label in names(weights)) {
      w <- weights[[label]][keep]
      y <- change[[key]][keep]
      first <- sum(pmax(w,0)*y)
      second <- sum(-pmin(w,0)*y)
      effect <- sum(w*y)
      stopifnot(abs(first-second-effect) < 1e-10)
      detail[[length(detail)+1L]] <- data.frame(run,adjustment = label,measure = key,left = first,
       right = second,effect,baseline_train = sum(w*baseline[[key]][keep]),baseline_test = sum(w*held[[key]][keep]))
    }
    cat("Rotation",run,"maximum standardized imbalance",max(abs(difference)),"\n")
  }
  outcomes <- bind_rows(detail)
  summary <- outcomes %>% group_by(measure,adjustment) %>%
    summarise(sd = sd(effect),low = min(effect),high = max(effect),start = mean(baseline_train),
              check = mean(baseline_test),mean = mean(effect),.groups = "drop") %>%
    select(measure,adjustment,mean,sd,low,high,start,check)
  list(rotation_results = outcomes,rotation_summary = summary,rotation_support = bind_rows(support),
       rotation_weights = table,rotation_samples = bind_rows(assignments),rotation_balance = bind_rows(checks))
}
