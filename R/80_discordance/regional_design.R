# 80_discordance/regional_design.R
# Signal type, feature families and cohort restrictions shared by the
# mean, ridge, tree and between-date comparisons.
source("80_discordance/regional_fields.R")
source("shared/formats.R")
regional_targets <- c("adult_T","adult_share","all_CAC_diff","all_CC_diff","adult_M","adult_H",
                      "adult_T_1","adult_T_2","adult_share_1","adult_share_2")
region_studies <- c("all","local","within100","far","without_genes","marked","deep","outside")
read_design <- function(mode) readRDS(file.path(discord_tables,paste0("design_",mode,".rds")))
# Both genotypes contribute to the adjustment level. Changing from
# raw to rank does not make this a prediction from controls alone.
predictor_families <- function(variables,mode) {
  marks <- c(adult_ub="U",P12_ub="u",adult_ac="A",P12_ac="a",
       adult_me3="K27",P12_me3="k27",adult_k36me2="K36",adult_k36me3="K36tri",
       adult_ring="RING",adult_atac="open",adult_z="Z")
  base <- c(regional_base,"P13_meanpc","adult_meanpc")
  groups <- list()
  for (k in names(marks)) {
    id <- sub("_me3","_k27",k,fixed=TRUE)
    raw <- mode=="raw" && paste0(id,"_raw") %in% variables
    level <- if (raw) paste0(id,"_level") else paste0(k,"_meanrank")
    base <- c(base,level)
    groups[[marks[k]]] <- if (raw) paste0(id,"_raw") else paste0(k,"_response")
  }
  # K4 is a midpoint-count measurement in both sensitivity models.
  base <- c(base,"adult_k4_level")
  groups$K4 <- "adult_k4_raw"
  groups$PC <- "adult_change"
  groups$earlyPC <- "P13_change"
  groups$RNA <- c(regional_rna[!startsWith(regional_rna,"clear")],
       "cov_mean_sq","cov_log_sq","cov_act","cov_logact","cov_size")
  groups$histone_U <- c(groups$U,groups$u)
  groups$acetylation <- c(groups$A,groups$a)
  groups$activity <- c(groups$acetylation,groups$open,groups$RNA)
  groups$architecture <- c(groups$PC,groups$earlyPC)
  groups$early <- c(groups$a,groups$u,groups$k27,groups$earlyPC)
  all <- unique(c(base,unlist(groups,use.names=FALSE)))
  stopifnot(all(all %in% variables))
  list(base=base,groups=groups,all=all)
}

# Start with a common model. A comparison key lists the fields
# omitted from the smaller fit and the exact larger fit used.
nested_sets <- function(family) {
  groups <- family$groups
  models <- list(all=family$all)
  comparisons <- list()
  contrast <- function(before,after,label) data.frame(model=label,base=before,full=after)
  for (key in names(groups)) {
    label <- paste0("no_",key)
    models[[label]] <- setdiff(models$all,groups[[key]])
    comparisons[[key]] <- contrast(label,"all",paste0("added_",key))
  }
  # Separate tests of early DNA information and other cytosine
  # contexts. Omit the CAC outcome whenever CAC is a predictor.
  extra <- list(early_DNA=c("P12_T_ctrl","P12_T","P12_share_ctrl","P12_share"),CAC="all_CAC_diff")
  for (key in names(extra)) {
    before <- paste0("no_U_",key)
    after <- paste0("all_",key)
    models[[before]] <- c(models$no_histone_U,extra[[key]])
    models[[after]] <- c(models$all,extra[[key]])
    comparisons[[before]] <- contrast(before,after,paste0("added_both_U_after_",key))
    comparisons[[after]] <- contrast("all",after,paste0("added_",key))
  }
  for (key in c("U","u","A","a","earlyPC","PC","K36","K27","k27","RNA")) {
    tag <- paste0("all_early_DNA_no_",key)
    models[[tag]] <- setdiff(models$all_early_DNA,groups[[key]])
    comparisons[[tag]] <- contrast(tag,"all_early_DNA",paste0("added_",key,"_after_P12_DNA"))
  }
  # The robustness test drops the K36me3 and RING1B response
  # columns. Their levels stay in the base adjustment.
  models$robust <- setdiff(models$all,c(groups$K36tri,groups$RING))
  models$robust_no_U <- setdiff(models$robust,groups$histone_U)
  comparisons$robust <- contrast("robust_no_U","robust","added_both_U_robust")
  models$no_U_no_K36 <- setdiff(models$no_histone_U,groups$K36)
  comparisons$K36_alt <- contrast("no_U_no_K36","no_K36","added_both_U_noK36")
  models$activity <- c(family$base,groups$activity)
  models$activity_U <- c(models$activity,groups$histone_U)
  comparisons$activity_pair <- contrast("activity","activity_U","added_both_U_activity")
  list(models=models,comparisons=do.call(rbind,comparisons))
}

# For within-neighborhood comparisons, subtract a local mean from
# both predictors and outcomes. Accumulate each group's rows in the
# observed order, compensating the sum as in the original groupby.
# With 25 kb bins the longest group has forty rows.
center_within <- function(x,group) {
  matrix <- as.matrix(x)
  stopifnot(all(is.finite(matrix)))
  id <- match(group,unique(group))
  counts <- tabulate(id)
  sequence <- ave(seq_along(id),id,FUN=seq_along)
  total <- remainder <- matrix(0,length(counts),ncol(matrix))
  for (i in split(seq_along(group),sequence)) {
    k <- id[i]
    value <- matrix[i,,drop=FALSE]-remainder[k,,drop=FALSE]
    updated <- total[k,,drop=FALSE]+value
    remainder[k, ] <- (updated-total[k,,drop=FALSE])-value
    total[k, ] <- updated
  }
  center <- total/counts
  as.data.frame(matrix-center[id, ,drop=FALSE])
}

# Base eligibility is shared. The 'far' comparison replaces outcomes
# by a distinct assay support after removing extended ATAC peaks.
# 'outside' also removes these peaks from the adult ubiquitin signal.
region_cohort <- function(t,cohort,variables,targets) {
  fields <- unique(c(variables,targets))
  stopifnot(all(fields %in% names(t)))
  if (cohort %in% c("local","within100")) {
    width <- if (cohort=="local") 1000000L else 100000L
    minimum <- if (cohort=="local") 20L else 3L
    group <- paste(t$chrom,t$start%/%width)
    i <- match(group,unique(group))
    use <- tabulate(i)[i]>=minimum
    z <- t[use, ]
    z[fields] <- center_within(z[fields],group[use])
  } else if (cohort %in% c("far","outside")) {
    ok <- t$full_n>=10L & is.finite(t$full_fraction) & is.finite(t$far_CAC_diff) & is.finite(t$far_CC_diff)
    if (cohort=="outside") {
      if (!"kept_bp" %in% names(t)) stop("The outside comparison requires kept_bp")
      ok <- ok & is.finite(t$ub_outside) & t$kept_bp>=12500
    }
    z <- t[which(ok), ]
    if (cohort=="outside") z$adult_ub_response <- z$ub_outside
    z[regional_targets[1:4]] <- z[c("full_total","full_fraction","far_CAC_diff","far_CC_diff")]
  } else {
    keep <- switch(cohort,without_genes=t$clear_all_0 & t$cov_count==0L,
           marked=t$both & t$flip,deep=t$all_CAC_n>=400L & t$exact_n>=100L,
           all=rep(TRUE,nrow(t)),stop("Unknown model cohort ",cohort))
    z <- t[which(keep), ]
  }
  stopifnot(length(unique(z$chrom))==19L)
  rownames(z) <- NULL
  z
}

# 'source' uses the original vector log2 and log1p primitives. The
# grid, transformations and row choices are the same in both routes.
model_input <- function(arithmetic="source") {
  x <- regional_data()
  if (arithmetic=="source") {
    log_data <- readRDS("80_discordance/ordered/regional_chromatin.rds")
    i <- match(paste(x$chrom,x$start),paste(log_data$chrom,log_data$start))
    stopifnot(!anyNA(i),!anyDuplicated(i))
    columns <- setdiff(names(log_data),c("chrom","start"))
    x[columns] <- log_data[i,columns]
  }
  t <- x[x$valid, ]
  t$cov_mean_sq <- t$cov_mean^2
  t$cov_log_sq <- t$cov_log^2
  t$cov_act <- t$cov_mean*t$cov_change
  t$cov_logact <- t$cov_log*t$cov_logfold
  t$cov_size <- log1p(t$cov_count)
  if (arithmetic=="source") {
    np <- reticulate::import("numpy",convert=FALSE)
    t$cov_size <- array_from_file(np$log1p(np$array(as.numeric(t$cov_count))))
  }
  t
}
