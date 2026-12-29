# 53_sequence/section_53p_separate_pools.R
# Can shared DNA measurement error explain a conditional sequence effect?
# Unit: a within-window cross-product of different sex pools at one CpG.
# Inputs: 53g masks and sequence, 53d predictors, 01c raw measurements.
# Outputs: 53_sequence/tables/moments_{3,8}.rds, support tables, and full-end sensitivities.
# Working directory: research/R
# Rscript 53_sequence/section_53p_separate_pools.R

source("53_sequence/crossed_measurements.R")
tables <- "53_sequence/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
depths <- c(3L,8L)
data.table::setDTthreads(1L)
pools <- dna_pools()
profile <- read_preferences()
groups <- c(basic_regions,age_regions)
print(roles <- age_roles(1,1,pools))

# 1. A qualifying window needs at least two positions covered in all
# eight held-out libraries. The screen and depth restrictions depend
# on different controls. Preserve both in the audit trail.
measure_chromosome <- function(chr) {
  q <- word_population(chr)
  full <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$full_end
  wanted <- group_table(q$masks)$group %in% groups
  selected <- Reduce("|",c(q$masks[wanted],full))
  use <- which(selected[q$region])
  q$sub <- q$sub[use]
  region <- q$region[use]
  y <- lab_measurements(chr,q)
  z <- profile$profiles["primary",q$code[use]+1L,sequence_terms]
  columns <- function(ids) as.vector(outer(1:5,5L*(ids-1L),"+"))
  metadata <- matrices <- list()
  for (depth in depths) for (i in 1:4) {
    split <- age_screens[i]
    held <- age_roles(age_folds$early[i],age_folds$late[i],pools)$test
    covered <- rowSums(y[,5L*as.vector(held),drop=FALSE]<depth)==0L
    size <- tabulate(region[covered],nrow(q$windows))
    keep <- which(covered & size[region]>=2)
    windows <- region[keep]
    # 2. Generate the same predictor set on independently sampled
    # controls. Cross the centered observations and average the two
    # directions to obtain a symmetric moment matrix.
    female <- crossed_features(y[keep,columns(held[,1])],z[keep, ])
    male <- crossed_features(y[keep,columns(held[,2])],z[keep, ])
    keys <- paste0(groups,ifelse(groups %in% basic_regions,"00",split))
    masks <- setNames(q$masks[keys],groups)
    masks$P20_low_restored <- full$P20_low00
    masks$P20_high_restored <- full$P20_high00
    for (group in names(masks)) {
      flag <- masks[[group]][windows]
      if (!any(flag)) next
      reg <- windows[flag]
      moment <- cross_moment(female[flag, ,drop=FALSE],male[flag, ,drop=FALSE],reg)
      stopifnot(min(diag(moment)[1:6])>= -1e-8)
      k <- length(metadata)+1L
      metadata[[k]] <- data.frame(depth,chrom=chr,group,split,n_tiles=1+sum(diff(reg)!=0L),n_dyads=length(reg))
      matrices[[k]] <- moment
    }
  }
  cat(chr,length(matrices),"sets of cross-products\n")
  list(meta=dplyr::bind_rows(metadata),values=matrices)
}
results <- parallel::mclapply(paste0("chr",1:19),measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(results[[bad[1]]])
info <- dplyr::bind_rows(lapply(results,"[[","meta"))
matrices <- unlist(lapply(results,"[[","values"),recursive=FALSE,use.names=FALSE)
for (depth in depths) for (restored in c(FALSE,TRUE)) {
  i <- which(info$depth==depth & endsWith(info$group,"_restored")==restored)
  support <- info[i,setdiff(names(info),"depth")]
  support$idx <- ave(seq_len(nrow(support)),support$chrom,FUN=seq_along)-1L
  prefix <- file.path(tables,paste0("moments_",depth,if (restored) "_full_end" else ""))
  write_precise(support,paste0(prefix,"_support.tsv"))
  saveRDS(list(fields=cross_fields,support=support,values=matrices[i]),paste0(prefix,".rds"))
  cat(nrow(support),"comparisons in",prefix,"\n")
}
