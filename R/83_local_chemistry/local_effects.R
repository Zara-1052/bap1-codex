# 83_local_chemistry/local_effects.R
# Carry a single sex and measured adult batch in every comparison.
# Use the same two DNA folds for the date-matched peaks and an
# explicit single-pair code for each of the earlier assignments.
source("82_spatial_matches/matched_dna.R")
source("82_spatial_matches/spatial_contrasts.R")
source("83_local_chemistry/paired_bands.R")
single_pair_design <- function() {
  earlier <- readRDS(file.path(match_tables,"earlier_weights.rds"))
  earlier$mark_fold <- earlier$fold%%2L
  earlier$sex <- earlier$fold%/%2L
  new <- balance_results("w",c("main","distal"),"group")
  new <- new[new$model=="control", ]
  new$mark_fold <- new$fold
  new$sex <- 0L
  male <- new
  male$sex <- 1L
  male$fold <- male$fold+2L
  result <- dplyr::bind_rows(new,male,earlier)
  stopifnot(all(result$fold==2L*result$sex+result$mark_fold))
  result
}
# Extract the appropriate female or male held-out percentage for
# every assignment after first averaging *levels* with its fixed weights.
odds_by_assignment <- function(blocks,dna,zone) {
  key <- blocks$keys
  fields <- paste0("T",8:15)
  y <- assigned_means(blocks,dna[fields])
  position <- 1L-key$fold%%2L+2L*(key$fold%/%2L)
  select <- function(offset) {
    index <- cbind(rep(seq_len(nrow(key)),20L),rep(1:20,each=nrow(key)),rep(position+offset,20L))
    matrix(y[index],nrow=nrow(key))
  }
  ctrl <- select(1L)
  mut <- select(5L)
  stopifnot(min(ctrl,mut)>0,max(ctrl,mut)<100)
  log_odds <- (qlogis(mut/100)-qlogis(ctrl/100))/log(2)
  colnames(log_odds) <- paste0("lo",0:19)
  data.frame(key,log_odds,T=mut[,1]-ctrl[,1],ctrl=ctrl[,1],mut=mut[,1],zone,row.names=NULL)
}

# The 83a within-band match changes which windows have shared mass.
# Compute the original and rematched means on the identical subset.
# A window gets its fixed arm weight after the CpGs in it are averaged.
compare_pair <- function(measured,original,blocks,sex,band,rule) {
  stopifnot(identical(measured$row,original$row))
  vars <- c("T","H","C","CH")
  fields <- unlist(lapply(vars,function(key) paste0(key,c("x","y"))))
  pull <- function(data,tag) {
    source <- sub("([xy])$",paste0(sex,"\\1"),fields)
    result <- as.matrix(data[source])
    colnames(result) <- paste0(tag,"_",fields)
    result
  }
  available <- measured$mass>0
  y <- cbind(pull(measured,"matched"),pull(original,"original"),one=1,support=measured$mass)
  # Renormalize over represented anchors in every omission instead of
  # treating their absence as a zero change.
  amount <- as.matrix(blocks$weights%*%(y*available))
  k <- nrow(blocks$keys)
  dim(amount) <- c(19L,k,ncol(y))
  sums <- function(column) {
    by <- t(amount[, ,match(column,colnames(y))])
    total <- rowSums(by)
    cbind(total,total-by)
  }
  retained <- sums("one")
  stopifnot(min(retained)>.001)
  result <- data.frame(blocks$keys,pair=band,strata=rule,retained=retained[,1],
                 support=sums("support")[,1]/retained[,1])
  for (tag in c("matched","original")) for (key in vars) {
    prefix <- paste(tag,key,sep="_")
    first <- sums(paste0(prefix,"x"))/retained
    second <- sums(paste0(prefix,"y"))/retained
    result[[paste0(prefix,"x")]] <- first[,1]
    result[[paste0(prefix,"y")]] <- second[,1]
    if (key=="T") result[paste0(tag,0:19)] <- first-second
  }
  result
}
# Combine assignments within a model. Differences compare the same
# regions and omissions as the two group means. A support count belongs
# only to a group, so it is undefined for a difference between groups.
band_contrasts_table <- function(d,by) {
  labels <- c(model_keys,by)
  columns <- setdiff(names(d),c(allocation_keys,by))
  identifiers <- do.call(paste,d[labels])
  pieces <- split(d,identifiers)
  blocks <- lapply(pieces,function(data) {
    groups <- data$group
    sizes <- table(groups)
    stopifnot(length(unique(as.numeric(sizes)))==1L)
    totals <- rowsum(as.matrix(data[columns]),groups)
    averages <- totals/as.numeric(sizes[rownames(totals)])
    tests <- eligible_contrasts(rownames(averages),arm_contrasts)
    results <- lapply(names(tests),function(label) {
      signs <- tests[[label]]
      value <- colSums(averages[names(signs), ,drop=FALSE]*signs)
      keep <- !grepl("[0-9]$",names(value))
      summary <- as.list(value[keep])
      stems <- if ("zone" %in% by) "lo" else c("original","matched")
      for (stem in stems) {
        all <- value[paste0(stem,0:19)]
        half <- 2.100922*sqrt(18/19*sum((all[-1]-mean(all[-1]))^2))
        summary[paste0(stem,c("_change","_lower","_upper"))] <- as.list(unname(all[1]+c(0,-half,half)))
      }
      if (length(signs)>1L) {
        summary$retained <- NULL
        summary$support <- NULL
      }
      data.frame(data[1,labels],contrast=label,summary,row.names=NULL)
    })
    dplyr::bind_rows(results)
  })
  dplyr::bind_rows(blocks)
}
