# 94_scale_review/section_94n05b_why_offsets_differ.R
# Why do the two 10 kb comparisons produce different estimates?
# Unit    The same adult library and the same genomic bin in 94n02 and 24nc.
# Inputs  94n01 masks, 94n02 counts and 24nc adult bin matrices.
# Outputs 94_scale_review/tables/{choices_by_date.tsv,bin_crosswalk.tsv.gz,
#         changed_weights.rds,estimator_components.tsv}.
# From research/R in mariner_env run
# Rscript 94_scale_review/section_94n05b_why_offsets_differ.R

source("94_scale_review/scale_inputs.R")
source("94_scale_review/pair_estimators.R")
bins <- readRDS(file.path(tables,"bin_eligibility.rds"))[["10000"]]
all <- readRDS(file.path(tables,"fragment_bins.rds"))[["10000"]]
matrix_dir <- file.path(normalization,"matrices")
source <- readRDS(file.path(matrix_dir,"adult_H2AK119ub.rds"))
grid <- readRDS(file.path(matrix_dir,"adult_bins.rds"))$kb10
metadata <- read_scale("libraries.tsv")
dates <- sort(unique(metadata$collection_date))

# 1. The two count definitions differ even at identical genomic bins.
# Chapter 24 drops a fragment whose own midpoint is unreadable. This
# review first checks eligibility of the entire bin and includes every
# retained midpoint inside it. Match the chromosome and zero-based start.
i <- match(paste(bins$chr,bins$start),paste(grid$chrom,grid$start))
stopifnot(!anyNA(i),!anyDuplicated(i),identical(colnames(all),colnames(source$kb10)),
   identical(colnames(all),metadata$public_name),all(grid$rf_direct[-i]<.5),
   all(bins$half_readable==(grid$rf_direct[i]>=.5)))
readable <- source$kb10[i,,drop=FALSE]
depth <- colSums(source$kb10)
stopifnot(all(readable<=all),all(depth==metadata$readable_total))
bins$chapter_24 <- i
bins$earlier_keep <- grid$rf[i]>=.5
bins$midpoints <- rowSums(all)
bins$readable_midpoints <- rowSums(readable)
print(with(bins,table(keep,half_readable,earlier_keep)))
print(head(subset(bins,keep & midpoints!=readable_midpoints)))
save_scale(bins,"bin_crosswalk.tsv.gz")

# 2. Keep the same four dates. A single common reference can shift a
# date estimate because a trimmed comparison need not be transitive.
by_date <- function(scale) {
  d <- metadata
  vapply(dates,function(day) {
    select <- d$collection_date==day
    mean(scale[select & d$genotype=="mut"])-mean(scale[select & d$genotype=="ctrl"])
  },numeric(1))
}
paired_tmm <- function(x,depth,trim,weighted) {
  selected <- estimates <- list()
  for (day in dates) {
    here <- metadata$collection_date==day
    cases <- which(here & metadata$genotype=="mut")
    controls <- which(here & metadata$genotype=="ctrl")
    values <- numeric()
    for (mut in cases) for (ctrl in controls) {
      test <- estimate_pair(x[,mut],x[,ctrl],depth[mut],depth[ctrl],trim,weighted)
      id <- paste(colnames(x)[mut],colnames(x)[ctrl])
      selected[[id]] <- test$retained
      values[id] <- -test$log_factor
    }
    estimates[[day]] <- mean(values)
  }
  list(delta=unlist(estimates),selected=selected,reference="within date")
}
# RLE uses the same definition across this exercise. Only the
# supporting bins, their counts and the denominator vary.
measure <- function(x,include,denominator=NULL,trim="quantile",weighted=FALSE,common=FALSE) {
  z <- x[include,,drop=FALSE]
  if (is.null(denominator)) denominator <- colSums(z)
  supported <- rowSums(z==0)==0
  a <- log(z[supported,,drop=FALSE])
  factors <- exp(apply(a-rowMeans(a),2,median))
  rle <- by_date(log2(denominator/factors))
  if (common) {
    result <- common_tmm(z,denominator)
    tmm <- by_date(result$multiplier)
  } else {
    result <- paired_tmm(z,denominator,trim,weighted)
    tmm <- result$delta
  }
  record <- data.frame(date=dates,n_bins=nrow(z),positive=sum(supported),reference=result$reference,
                       x_rle=as.numeric(rle),x_tmm=as.numeric(tmm))
  list(results=record,depth=denominator,rle_ids=which(include)[supported],
       selected=lapply(result$selected,function(i) which(include)[i]))
}

# 3. Starting from the direct 10 kb check, vary one choice per step.
# These increments are path-dependent. Changing their order would
# redistribute the differences. The last row restores exact support.
fits <- list()
fits$review <- measure(all,bins$keep)
print(fits$review$results)
fits$readable_midpoints <- measure(readable,bins$keep)
fits$all_readable_depth <- measure(readable,bins$keep,depth)
fits$include_cre <- measure(readable,bins$half_readable,depth)
fits$rounded_support <- measure(readable,bins$earlier_keep,depth)
fits$rank_trim <- measure(readable,bins$earlier_keep,depth,"rank")
fits$weighted <- measure(readable,bins$earlier_keep,depth,"rank",TRUE)
fits$chapter_24 <- measure(readable,bins$earlier_keep,depth,"rank",TRUE,TRUE)
fits$exact_support <- measure(readable,bins$half_readable,depth,"rank",TRUE,TRUE)
saveRDS(fits,file.path(tables,"changed_weights.rds"))

# 4. Record the signed change at every date. The two fitted endpoints
# retain chapter 24's original and revised 50% readability rules.
values <- do.call(rbind,lapply(names(fits),function(step)
             data.frame(step,fits[[step]]$results)))
values$step <- factor(values$step,levels=names(fits))
values <- values[order(values$date,values$step),]
values$rle_change <- ave(values$x_rle,values$date,FUN=function(x) c(0,diff(x)))
values$tmm_change <- ave(values$x_tmm,values$date,FUN=function(x) c(0,diff(x)))
print(subset(values,date==dates[2]))
save_scale(values,"choices_by_date.tsv")
components <- aggregate(cbind(x_rle,x_tmm,rle_change,tmm_change)~step,values,mean)
print(components)
save_scale(components,"estimator_components.tsv")
cat("Saved both endpoint definitions and all intermediate membership masks in",tables,"\n")
